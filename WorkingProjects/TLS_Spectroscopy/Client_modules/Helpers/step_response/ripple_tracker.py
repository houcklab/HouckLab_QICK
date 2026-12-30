"""Branch-preserving spectroscopy tracking. No instrument imports.

A translated late-time spectral template provides a correspondence coordinate.
The reported frequencies are sub-bin LOCAL extrema of measured columns within
that coordinate, not a causal-model fit or an envelope centroid. A second-order
path cost uses actual delay spacings. Missing and ambiguous measurements remain
NaN. Template registration and conditional localization error are diagnostics,
not proofs of the physical identity of any ripple.
"""
from dataclasses import dataclass, asdict, replace
import numpy as np
from scipy.ndimage import gaussian_filter1d
from scipy.signal import find_peaks, peak_prominences


@dataclass(frozen=True)
class Settings:
    spectral_sigma_bins: float = .35
    background_sigma_mhz: float = 3.
    tail_fraction: float = .30
    max_shift_mhz: float = 8.
    max_shift_fraction: float = .4
    correlation_min: float = .60
    peak_snr_min: float = 3.
    curvature_weight: float = .65
    max_candidates: int = 8
    ambiguity_correlation_gap: float = .025
    minimum_coverage: float = .80


def _noise(x):
    good=np.asarray(x)[np.isfinite(x)]
    if len(good)<5:return np.inf
    d=np.diff(good,2)
    return max(float(1.4826*np.median(np.abs(d-np.median(d)))/np.sqrt(6)),1e-8)


def _peak_x(f,y,k):
    if k<=0 or k>=len(f)-1:return f[k]
    a,b,c=y[k-1:k+2];den=a-2*b+c
    shift=np.clip(.5*(a-c)/den,-.5,.5) if den<0 else 0.
    return float(f[k]+shift*(f[k+1]-f[k]))


def _path(time, shifts, scores, settings):
    # Candidate correlation maxima; keep every alias strong enough to compete.
    cand=[]
    for col in scores.T:
        peaks=find_peaks(col)[0]
        peaks=np.unique(np.r_[peaks,np.argmax(col)])
        cand.append(peaks[np.argsort(col[peaks])[-settings.max_candidates:]])
    n=len(time);em=[8*(1-scores[c,i]) for i,c in enumerate(cand)]
    if n<3:return np.array([c[np.argmin(e)] for c,e in zip(cand,em)])
    a,b=shifts[cand[0]],shifts[cand[1]]
    cost=em[0][:,None]+em[1][None,:]+.05*((b[None,:]-a[:,None])/(.25+.20*(time[1]-time[0])))**2
    back=[]
    for j in range(2,n):
        a,b,c=[shifts[cand[k]] for k in (j-2,j-1,j)]
        dt0,dt1=time[j-1]-time[j-2],time[j]-time[j-1]
        v0=(b[None,:]-a[:,None])/dt0
        v1=(c[None,:]-b[:,None])/dt1
        bend=(v1[None,:,:]-v0[:,:,None])*min(dt0,dt1)
        scale=.20+.025*np.sqrt(dt0*dt1)
        penalty=settings.curvature_weight*np.minimum((bend/scale)**2,36)
        transition=cost[:,:,None]+penalty
        ix=np.argmin(transition,axis=0);back.append(ix)
        cost=np.min(transition,axis=0)+em[j][None,:]+.05*((c[None,:]-b[:,None])/(.25+.20*dt1))**2
    i,j=np.unravel_index(np.argmin(cost),cost.shape)
    ids=np.zeros(n,dtype=int);ids[-2:]=[i,j]
    for k in range(n-1,1,-1):ids[k-2]=back[k-2][ids[k-1],ids[k]]
    return np.array([cand[k][ids[k]] for k in range(n)])



def reference_template_on_grid(frequency_mhz, reference, *, anchor_mhz=None):
    """Select an exact aligned subwindow; never resample or reanchor a prior."""
    f = np.asarray(frequency_mhz, dtype=float)
    ref_f = np.asarray(reference['template_frequency_mhz'], dtype=float)
    template = np.asarray(reference['template_profile'], dtype=float)
    if (f.ndim != 1 or ref_f.ndim != 1 or len(f) < 2 or len(ref_f) < 2
            or template.shape != ref_f.shape or not np.all(np.isfinite(template))
            or not np.all(np.isfinite(f)) or not np.all(np.isfinite(ref_f))):
        raise ValueError('Invalid saved ripple frequency grid or profile')
    step = ref_f[1] - ref_f[0]
    if (step <= 0 or not np.allclose(np.diff(ref_f), step, rtol=0, atol=1e-6)
            or not np.allclose(np.diff(f), step, rtol=0, atol=1e-6)):
        raise ValueError('Saved ripple frequency grid requires the original spacing')
    indices = np.rint((f-ref_f[0])/step).astype(int)
    if (np.any(indices < 0) or np.any(indices >= len(ref_f))
            or not np.allclose(ref_f[indices], f, rtol=0, atol=1e-6)):
        raise ValueError('Saved ripple frequency grid only permits an aligned subwindow')
    if anchor_mhz is not None and not f[0]+2*step < anchor_mhz < f[-1]-2*step:
        raise ValueError('Anchor must remain inside the cropped spectrum with a two-bin margin')
    return template[indices].copy()


def track_map(time_us, frequency_mhz, image, *, polarity='bright', anchor_mhz=None, settings=None, template_reference=None):
    cfg = settings or Settings()
    if template_reference is not None:
        saved = template_reference.get('tracking_settings')
        if saved is not None:
            cfg = Settings(**saved)
        return _track_map(time_us, frequency_mhz, image, polarity=polarity,
                          anchor_mhz=anchor_mhz, settings=cfg,
                          template_reference=template_reference)
    result = _track_map(time_us, frequency_mhz, image, polarity=polarity,
                        anchor_mhz=anchor_mhz, settings=cfg)
    # A resolved ripple correspondence must never be replaced by a blurred
    # envelope, even if its contact/coverage gate rejects the correction.
    if result['quality_accepted'] or np.nanmedian(result['registration_correlation']) >= cfg.correlation_min:
        return result
    f = np.asarray(frequency_mhz, dtype=float)
    df = float(np.median(np.abs(np.diff(f))))
    broad_cfg = replace(cfg, spectral_sigma_bins=2.,
                        background_sigma_mhz=max(cfg.background_sigma_mhz, 12*df),
                        max_shift_mhz=max(cfg.max_shift_mhz, .4*np.ptp(f)))
    broad = _track_map(time_us, f, image, polarity=polarity,
                       anchor_mhz=anchor_mhz, settings=broad_cfg)
    if broad['quality_accepted'] and len(broad['branches']) == 1:
        broad['method'] = 'template_registration_broad_single_line_v1'
        broad['fallback_from_quality_reasons'] = result['quality_reasons']
        return broad
    aligned = _aligned_single_line_reference(time_us, f, image, polarity, broad_cfg)
    if aligned is not None:
        aligned_cfg = replace(broad_cfg, max_shift_mhz=max(broad_cfg.max_shift_mhz,
            float(np.max(abs(f-aligned['alignment']['anchor_mhz'])))), max_shift_fraction=.9)
        candidate = _track_map(time_us, f, image, polarity=polarity,
                               anchor_mhz=anchor_mhz, settings=aligned_cfg,
                               template_reference=aligned)
        if candidate['quality_accepted'] and len(candidate['branches']) == 1:
            candidate['method'] = 'template_registration_aligned_single_line_v1'
            candidate['fallback_from_quality_reasons'] = result['quality_reasons']
            candidate['template_alignment'] = aligned['alignment']
            return candidate
    return result


def _aligned_single_line_reference(time_us, frequency_mhz, image, polarity, cfg):
    t = np.asarray(time_us, dtype=float)
    f = np.asarray(frequency_mhz, dtype=float)
    raw = np.asarray(image, dtype=float)
    if f[1] < f[0]:
        f, raw = f[::-1], raw[::-1]
    df = f[1]-f[0]
    kernel = np.zeros(2*int(np.ceil(5*cfg.spectral_sigma_bins))+1)
    kernel[len(kernel)//2] = 1.
    noise_gain = np.linalg.norm(gaussian_filter1d(kernel, cfg.spectral_sigma_bins))
    columns, centers, times = [], [], []
    late = np.flatnonzero(t >= t[-1]-cfg.tail_fraction*(t[-1]-t[0]))
    for j in late:
        if not np.all(np.isfinite(raw[:, j])):
            continue
        smooth = gaussian_filter1d(raw[:, j], cfg.spectral_sigma_bins)
        fg = (1 if polarity == 'bright' else -1)*(smooth-gaussian_filter1d(
            smooth, max(2, cfg.background_sigma_mhz/df)))
        pk, props = find_peaks(fg, prominence=0)
        order = np.argsort(props['prominences'])[::-1]
        if not len(order):
            continue
        k = pk[order[0]]
        prominence = props['prominences'][order[0]]
        if (min(k, len(f)-1-k) < 3 or prominence < 4*noise_gain*_noise(raw[:, j]) or
                (len(order) > 1 and prominence < 2*props['prominences'][order[1]])):
            continue
        columns.append(fg/max(np.percentile(abs(fg), 90), 1e-8))
        centers.append(_peak_x(f, fg, k))
        times.append(float(t[j]))
    if len(columns) < max(3, int(np.ceil(.8*len(late)))):
        return None
    anchor = float(np.median(centers))
    aligned = np.array([np.interp(f+c-anchor, f, col, left=np.nan, right=np.nan)
                        for col, c in zip(columns, centers)])
    valid = np.sum(np.isfinite(aligned), axis=0) >= max(2, len(columns)//2)
    template = np.zeros(len(f))
    template[valid] = np.nanmedian(aligned[:, valid], axis=0)
    return {'template_frequency_mhz': f, 'template_profile': template,
            'alignment': {'time_us': times, 'centers_mhz': centers,
                          'anchor_mhz': anchor}}


def _track_map(time_us, frequency_mhz, image, *, polarity='bright', anchor_mhz=None, settings=None, template_reference=None):
    """Return measured ripple track(s) and explicit support/ambiguity flags.

    anchor_mhz identifies a peak in the late-time template, never an expected
    target frequency. A saved template_reference preserves the original branch
    correspondence on subsequent corrected maps, allowing aligned subwindows
    of the original grid with unchanged spacing and frequency reference.
    Automatic selection chooses its most prominent peak and
    reports the other strong template branches too. A ripple is NOT guaranteed
    to be the bare qubit frequency. Supply a calibrated anchor only if known.
    """
    cfg=settings or Settings()
    t=np.asarray(time_us,dtype=float);f=np.asarray(frequency_mhz,dtype=float);raw=np.asarray(image,dtype=float)
    if t.ndim!=1 or f.ndim!=1 or len(t)<3 or len(f)<15 or raw.shape!=(len(f),len(t)):
        raise ValueError('Expected >=15 frequencies x >=3 delays')
    if not np.all(np.isfinite(t)) or not np.all(np.diff(t)>0) or not np.all(np.isfinite(f)):
        raise ValueError('Delays must be finite and strictly increasing')
    if np.all(np.diff(f)<0):f=f[::-1];raw=raw[::-1]
    if not np.all(np.diff(f)>0):raise ValueError('Frequencies must be strictly monotonic')
    df=float(np.median(np.diff(f)))
    if not np.allclose(np.diff(f),df,rtol=.01,atol=1e-9):raise ValueError('Use a uniformly sampled frequency grid')
    if polarity not in ['bright','dark']:raise ValueError('polarity must be bright or dark')
    sign=1 if polarity=='bright' else -1
    finite=np.isfinite(raw);valid=np.sum(finite,axis=0)>=.6*len(f)
    filled=np.zeros_like(raw)
    for j in range(len(t)):
        if np.any(finite[:,j]):filled[:,j]=np.interp(f,f[finite[:,j]],raw[finite[:,j],j])
    smooth=gaussian_filter1d(filled,cfg.spectral_sigma_bins,axis=0)
    foreground=sign*(smooth-gaussian_filter1d(smooth,max(2,cfg.background_sigma_mhz/df),axis=0))
    tail=(t>=t[-1]-cfg.tail_fraction*(t[-1]-t[0]))&valid
    # Never widen a sparse late-time interval into the moving transient.
    # A single observed late frame is usable, with ordinary support checks.
    if not np.any(tail) and np.any(valid):tail[np.flatnonzero(valid)[-1]]=True
    if np.sum(tail)<1:raise ValueError('No observed late-time template')
    scale=np.percentile(np.abs(foreground),90,axis=0);scale=np.maximum(scale,1e-8)
    norm=foreground/scale
    if template_reference is None:
        template=np.median(norm[:,tail],axis=1)
    else:
        template=reference_template_on_grid(f, template_reference, anchor_mhz=anchor_mhz)
    # Identify peaks on the original reference, not on the cropped subset.
    # Otherwise cropping changes the noise estimate and can erase a known neighbour.
    identity_f = f if template_reference is None else np.asarray(template_reference['template_frequency_mhz'], dtype=float)
    identity_template = template if template_reference is None else np.asarray(template_reference['template_profile'], dtype=float)
    peaks,props=find_peaks(identity_template,prominence=max(.12,3*_noise(identity_template)),distance=2)
    if len(peaks)==0:peaks=np.array([int(np.argmax(identity_template))])
    prominence=peak_prominences(identity_template,peaks)[0]
    order=np.argsort(prominence)[::-1]
    strong=peaks[order[prominence[order]>=.35*np.max(prominence)]]
    if anchor_mhz is None:primary=int(peaks[order[0]])
    else:
        if not f[0]<anchor_mhz<f[-1]:raise ValueError('Anchor lies outside spectrum')
        primary=int(peaks[np.argmin(np.abs(identity_f[peaks]-anchor_mhz))])
    if not f[0] < identity_f[primary] < f[-1]:
        raise ValueError('Anchor reference peak lies outside cropped spectrum')
    strong=strong[(identity_f[strong] > f[0]) & (identity_f[strong] < f[-1])]
    strong=np.unique(np.r_[primary,strong])
    # Only label physically observed template peaks. Absolute branch selection
    # remains explicit even when their common motion is unambiguous.
    anchors=np.array([_peak_x(identity_f,identity_template,k) for k in strong])
    primary_id=int(np.flatnonzero(strong==primary)[0])
    maxshift=min(cfg.max_shift_mhz,cfg.max_shift_fraction*(f[-1]-f[0]))
    shifts=np.arange(-maxshift,maxshift+df/8,df/4)
    scores=np.full((len(shifts),len(t)),-1.)
    for i,s in enumerate(shifts):
        ref=np.interp(f-s,f,template,left=np.nan,right=np.nan)
        use=np.isfinite(ref)
        ref=ref[use];ref=ref-np.mean(ref)
        obs=norm[use];obs=obs-np.mean(obs,axis=0)
        den=np.linalg.norm(ref)*np.linalg.norm(obs,axis=0)
        scores[i]=np.divide(ref@obs,den,out=np.full(len(t),-1.),where=den>1e-12)
    scores[:,~valid]=0
    path=_path(t,shifts,scores,cfg)
    measured_shift=np.array([_peak_x(shifts,scores[:,j],k) for j,k in enumerate(path)])
    correlations=scores[path,np.arange(len(t))]
    kernel=np.zeros(2*int(np.ceil(5*cfg.spectral_sigma_bins))+1)
    kernel[len(kernel)//2]=1.
    # The peak prominence is measured after spectral filtering. Propagate
    # independent pixel noise through that filter, rather than comparing a
    # filtered peak against the larger unfiltered pixel noise. Ignoring the
    # background subtraction's noise reduction is conservative here.
    noise_gain=np.linalg.norm(gaussian_filter1d(kernel,cfg.spectral_sigma_bins))
    noise=np.array([_noise(raw[:,j]) for j in range(len(t))])*noise_gain
    branches=[]
    all_template_peaks=find_peaks(identity_template,prominence=max(.15,.10*np.ptp(identity_template),2*_noise(identity_template)))[0]
    template_peak_frequencies=identity_f[all_template_peaks]
    # Ambiguity measures alternative full-profile alignments, not adjacent
    # bins in the same correlation maximum.
    spacing=float(np.min(np.diff(anchors))) if len(anchors)>1 else max(1.,4*df)
    ambiguous=np.zeros(len(t),dtype=bool)
    for j,k in enumerate(path):
        rivals=find_peaks(scores[:,j])[0]
        rivals=rivals[np.abs(shifts[rivals]-shifts[k])>max(.6*spacing,3*df)]
        ambiguous[j]=bool(len(rivals) and np.max(scores[rivals,j])>scores[k,j]-cfg.ambiguity_correlation_gap)
    for a in anchors:
        guess=a+measured_shift
        neighbor=np.abs(anchors-a);neighbor=neighbor[neighbor>1e-8]
        radius=min(1.25,.43*np.min(neighbor)) if len(neighbor) else 1.25
        radius=max(.55*df,radius)
        freq=np.full(len(t),np.nan);snr=np.zeros(len(t));error=np.full(len(t),np.nan)
        reason=[]
        for j,g in enumerate(guess):
            why=[]
            pk,_=find_peaks(foreground[:,j]);pk=pk[np.abs(f[pk]-g)<=radius]
            if not valid[j]:why.append('missing_column')
            if correlations[j]<cfg.correlation_min:why.append('poor_profile_match')
            if ambiguous[j]:why.append('alignment_ambiguous')
            if not len(pk):why.append('no_local_peak')
            else:
                k=int(pk[np.argmin(np.abs(f[pk]-g))]);x=_peak_x(f,foreground[:,j],k)
                obs=np.all(finite[max(k-1,0):k+2,j])
                if not obs:why.append('missing_peak_pixels')
                prom=float(peak_prominences(foreground[:,j],[k])[0][0]);snr[j]=prom/noise[j]
                if snr[j]<cfg.peak_snr_min:why.append('weak_peak')
                if min(x-f[0],f[-1]-x)<2*df:why.append('band_edge')
                curvature=abs(foreground[k-1,j]-2*foreground[k,j]+foreground[k+1,j])
                error[j]=df*noise[j]/max(np.sqrt(2)*curvature,1e-10)
                if not why:freq[j]=x
            reason.append(';'.join(why))
        # A new strong neighbor absent from the template may merge with this
        # branch. If it reappears on the opposite side, withhold the contact
        # interval: its single merged maximum has no observable ownership.
        unexpected=np.zeros(len(t),dtype=bool)
        side=np.zeros(len(t))
        for j in range(len(t)):
            pk,pr=find_peaks(sign*smooth[:,j],prominence=0)
            if not len(pk) or not len(template_peak_frequencies):continue
            pk=pk[pr['prominences']>.6*np.max(pr['prominences'])]
            mismatch=np.min(abs(f[pk,None]-template_peak_frequencies[None,:]-measured_shift[j]),axis=1)
            pk=pk[(mismatch>max(.65,2.5*df))&(abs(f[pk]-guess[j])<3.)]
            if len(pk):
                unexpected[j]=True
                side[j]=np.sign(f[pk[np.argmin(abs(f[pk]-guess[j]))]]-guess[j])
        credible=unexpected & (correlations >= cfg.correlation_min) & ~ambiguous
        adjacent=unexpected[:-1] & unexpected[1:] & (side[:-1]*side[1:]>0)
        credible[:-1] |= adjacent
        credible[1:] |= adjacent
        contact=credible.copy()
        observed=np.flatnonzero(credible)
        for left,right in zip(observed[:-1],observed[1:]):
            if side[left]*side[right]<0:contact[left:right+1]=True
        for j in np.flatnonzero(contact):
            freq[j]=np.nan
            reason[j]+=(';' if reason[j] else '')+'unmodeled_neighbor_or_contact'
        branches.append(dict(anchor_mhz=float(a),frequency_mhz=freq,supported=np.isfinite(freq),peak_snr=snr,local_error_mhz=error,reasons=reason,registered_frequency_mhz=guess,contact_ambiguous=contact))
    result=dict(branches[primary_id])
    result.update(branches=branches,branch_index=primary_id,branch_identity_ambiguous=len(anchors)>1,
        frequency_axis_mhz=f,time_us=t,template=template,registration_shift_mhz=measured_shift,
        registration_correlation=correlations,registration_ambiguous=ambiguous,
        identity_review_required=bool(np.any(branches[primary_id]['contact_ambiguous'])),settings=asdict(cfg),polarity=polarity,method='template_registration_local_ripple_v1')
    coverage=float(np.mean(result['supported']))
    reasons=[]
    if coverage<cfg.minimum_coverage:reasons.append('insufficient_observed_peak_coverage')
    if result['identity_review_required']:reasons.append('unmodeled_neighbor_or_contact')
    result.update(coverage=coverage,quality_accepted=not reasons,quality_reasons=reasons)
    return result

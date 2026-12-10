"""Shared blank reduction. All inputs are dark-subtracted I,Q,U in common units."""
import numpy as np


def referenced_stokes(sample, reference, min_dolp, *, background=None, min_i=0.):
    """Direct I/Iref and polarization retention; blocked net I,Q,U per incident reference."""
    sample,ref = np.broadcast_arrays(np.asarray(sample,float),np.asarray(reference,float))
    if sample.shape[-1]!=3:
        raise ValueError("Expected I,Q,U on the last axis")
    if not 0 <= min_dolp <= 1:
        raise ValueError("Invalid minimum reference DoLP")
    result = np.full_like(sample,np.nan)
    ri, rq, ru = np.moveaxis(ref,-1,0)
    amp = np.hypot(rq,ru)
    valid_i = np.isfinite(ri) & (ri>min_i)
    if background is None:
        signal = sample
        valid_i &= signal[...,0]>min_i
    else:
        signal = sample-np.asarray(background,float)
    si,sq,su = np.moveaxis(signal,-1,0)
    np.divide(si,ri,out=result[...,0],where=valid_i)
    valid_p = valid_i & (amp>np.maximum(ri*min_dolp,0))
    # Divide the rotated linear Stokes by the incident DoLP; direct uses sample
    # intensity, blocked uses incident intensity so a zero net signal is valid.
    with np.errstate(divide="ignore",invalid="ignore"):
        factor = ri/si if background is None else 1.
        np.divide((sq*rq+su*ru)*factor,amp**2,out=result[...,1],where=valid_p)
        np.divide((su*rq-sq*ru)*factor,amp**2,out=result[...,2],where=valid_p)
    return result


def bracket(raw):
    """Input role order is dark, front blank, sample, rear blank; return sample and reference."""
    dark,front,sample,rear = np.moveaxis(np.asarray(raw,float),-2,0)
    return sample-dark,(front+rear)/2-dark


def qualified_reference(front,rear,min_dolp,min_i):
    """Require each bracketing exposure to support the requested normalization."""
    ref=(front+rear)/2
    for exposure in (front,rear):
        valid_i=np.isfinite(exposure[...,0]) & (exposure[...,0]>min_i)
        valid_p=valid_i & (np.hypot(exposure[...,1],exposure[...,2])>exposure[...,0]*min_dolp)
        ref[...,0]=np.where(valid_i,ref[...,0],np.nan)
        ref[...,1:]=np.where(valid_p[...,None],ref[...,1:],np.nan)
    return ref


def panel(direct,blocked,min_dolp,min_i=0.):
    dark,front,sample,rear = np.moveaxis(np.asarray(direct,float),-2,0)
    sample=sample-dark
    ref=qualified_reference(front-dark,rear-dark,min_dolp,min_i)
    parts = [referenced_stokes(sample,ref,min_dolp,min_i=min_i)]
    for ring in blocked:
        sample,back = bracket(ring)
        parts.append(referenced_stokes(sample,ref,min_dolp,background=back,min_i=min_i))
    return np.concatenate(parts,axis=-1)


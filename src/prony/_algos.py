import numpy as np
from scipy.linalg import toeplitz
from numpy.polynomial import Polynomial
from prony.utils import *

def prony_raw(signal, M, dm_denoiser=None, zcoeff_rtol=None, suppress_warnings=False):
    """Prony's method for sinusoidal signal decomposition.

    Signal model:
    signal[n] = \sum_{i=1}^K a[i] 2^{-n/d[i]} \cos(2\pi n / T[i] + \phi[i])
    
    The algo works in the complex domain:

    signal[n] = \sum_{i=1}^K alpha[i] z[i]^n,

    where 
        a[i] = |alpha[i]| (note, when removing the conjugate pair, we have to multiply by 2),
        d[i] = -1 / log2(|z[i]|),
        T[i] = 2 * pi / arg(z[i]),
        phi[i] = arg(alpha[i]).

    When obtaining the LHS values, we have to impose the following constraints:
    1. |z[i]| < 1, i.e. decaying sinusoid only.
    2. T[i] 
    3. Only those z[i] and alpha[i] are considered which have a complex conjugate partner, i.e. z[i], alpha[i] and z[i]*, alpha[i]* should be present.

    where |zvals[i]| < 1. 

    Returns Maybe[(zvals, zcoeffs)]
    """
    N = len(signal)
    H = toeplitz(signal[M-1:N-1], signal[:M][::-1]) # N-M x N 

    if dm_denoiser is not None:
        H = dm_denoiser(H)
        
    ## here i was computing the pinv via SVD like a dumbass
    # U, S, Vh = np.linalg.svd(H, full_matrices=False)
    # Sinvmat = np.zeros_like(S)
    # np.divide(1, S, out=Sinvmat, where=S!=0)
    # Sinvmat = np.diag(Sinvmat)
    # Hinv = Vh.T @ Sinvmat @ U.T
    Hinv = np.linalg.pinv(H)
    polycoeffs = np.dot(Hinv, signal[M:])
    poly = Polynomial(np.append(-polycoeffs[::-1], 1))
    zvals = poly.roots()

    # find PRV (polynomial root vandermonde) matrix
    # TODO: replace this with a check of repeating roots, cuz repeating roots <=> singular matrix
    PRV = np.empty((M, M), dtype=complex)
    for i in range(M):
        PRV[i, :] = np.power(zvals, i)
    try:
        PRVinv = np.linalg.inv(PRV)
    except np.linalg.LinAlgError:
        print(f"Warning: Singular PRV matrix. Roots: {zvals}")
        PRVinv = np.linalg.pinv(PRV)

    # find coeffs of z's, the damped sinusoids, and sort in reverse by zcoeff mag
    zcoeffs = np.dot(PRVinv, signal[:M])
    zcoeffs_argsort = np.argsort(np.abs(zcoeffs))[::-1]
    zcoeffs = zcoeffs[zcoeffs_argsort]
    zvals = zvals[zcoeffs_argsort]

    # keep values only with conjugate pairs. 
    # pairs will occur together due to sorting.
    tokeep = []
    for i in range(len(zvals)-1):
        if np.isclose(zvals[i], np.conj(zvals[i+1]), rtol=1e-2) \
                and np.isclose(zcoeffs[i], np.conj(zcoeffs[i+1]), rtol=1e-2):
            # effectively keep only positive frequency components
            if zvals[i].imag > 0:
                tokeep.append(i)
            else:
                tokeep.append(i+1)
            i += 1

    zvals = zvals[tokeep]
    zcoeffs = 2*zcoeffs[tokeep]

    # keep only decaying sinusoids (that's the signal model assumption)
    tokeep = np.abs(zvals) < 1
    # keep frequencies below Nyquist, f < 0.5 -> \omega < \pi -> \arg(z) < \pi
    tokeep &= np.angle(zvals) < np.pi
    # if not suppress_warnings and np.all(np.logical_not(tokeep)):
    #     print(f'Warning: All components removed by constraints!')
    if np.all(np.logical_not(tokeep)):
        return None
    
    zvals = zvals[tokeep]
    zcoeffs = zcoeffs[tokeep]
            
    # truncate small zcoeffs
    if zcoeff_rtol is not None and len(zvals) > 0:
        zcmax = np.abs(zcoeffs[0])
        zeromark = np.argmax(np.abs(zcoeffs) < zcoeff_rtol*zcmax)
        # if zeromark == 0 and not suppress_warnings:
        #     print('Warning: Truncating small zcoeffs led to empty array!')
        # TODO: a better way to handle small zcoeffs truncation?
        if zeromark == 0:
            return None
        zcoeffs = zcoeffs[:zeromark]
        zvals = zvals[:zeromark]
        
    # a, d, T, phi = z2hrparams(zvals, zcoeffs)
    # return a, d, T, phi
    return zvals, zcoeffs
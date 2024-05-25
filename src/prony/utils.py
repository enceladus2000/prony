import numpy as np

def gen_signal_from_params(N, a, d, T, phi):
	"""Signal model: h[n] = \sum_{i=1}^I a_i 2^{-n/d_i} \cos(2\pi n / T_i + \phi_i)"""
	I = len(a)
	h = np.zeros(N)
	n = np.arange(N)
	for i in range(I):
		h += a[i] * np.power(2, -n / d[i]) * np.cos(2*np.pi*n / T[i] + phi[i])
	return h

def pretty_print_params(a, d, T, phi):
	# print in scientific notation
	arr2scistr = lambda x: np.array2string(x, formatter={'float_kind':lambda x: f'{x:.2e}'}, separator=', ')
	arr2str = lambda x, p: np.array2string(x, precision=p, separator=', ')
	print("a: ", arr2scistr(a))
	print("d: ", arr2str(d, 1))
	print("T: ", arr2str(T, 1))
	print("ϕ: ", np.array2string(np.rad2deg(phi), separator=', ', formatter={'rad2deg':lambda x: f'{x:.1f}°'}))

def complex_to_real_params(zvals, zcoeffs):
    """Returns a, d, T, phi (in that order)- human readable (HR) params- from zvals and zcoeffs. """
    avals = np.abs(zcoeffs)
    dvals = -1/np.log2(np.abs(zvals))
    # Tvals = np.divide(2*np.pi, np.angle(zvals), where=np.angle(zvals)!=0, out=np.zeros_like(zvals, dtype=float))
    Tvals = 2*np.pi/np.angle(zvals)
    phi = np.angle(zcoeffs)
    return avals, dvals, Tvals, phi


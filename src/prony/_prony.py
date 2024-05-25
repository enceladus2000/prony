import numpy as np
from typing import TypeAlias
import numpy.typing as npt
from ._algos import prony_raw
from .utils import complex_to_real_params

Array1D: TypeAlias = npt.NDArray[np.float64]

class Prony:
	def __init__(
		self,
		order: int,
	):
		self.order = order
		
	def fit(self, signal: Array1D):
		self.signal = signal
		result = prony_raw(signal, self.order, None, None) 
		if result is None:
			raise ValueError("Prony decomposition failed, possibly due to insufficient data or constraints.")
		self.zvals_, self.zcoeffs_ = result
		self.a_, self.d_, self.T_, self.phi_ = complex_to_real_params(self.zvals_, self.zcoeffs_)
		return self
		
	def mse(self):
		if not hasattr(self, 'signal'):
			raise ValueError("Model has not been fit yet.")
		raise NotImplementedError
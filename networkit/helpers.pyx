# distutils: language=c++

from cython.operator cimport preincrement, dereference

from libcpp.vector cimport vector

import numpy as np

class ReducedFunctionalityWarning(Warning):
	"Reduced networkit functionality warning"
	pass

def ranked(sample):
	"""
	ranked(sample)

	Given a list of numbers, this function computes the rank of each value
	and returns a list of ranks where result[i] is the rank of
	the i-th element in the given sample. Ranks start at 1, and equal values
	get their average rank. A NaN value gets the rank NaN and does not count
	for the ranks of the other values.
	Currently used in networkit.profiling.profiling.

	Parameters
	----------
	sample : list(float)
		Input list of values.

	Returns
	-------
	list(float)
		Ranking of input values.
	"""
	# Imported here: scipy.stats is slow to import, and only profiling needs it.
	from scipy.stats import rankdata

	values = np.asarray(sample, dtype=float)
	ranks = np.full(values.shape, np.nan)
	valid = ~np.isnan(values)
	ranks[valid] = rankdata(values[valid])
	return ranks.tolist()

# Cython helper functions
def stdstring(pystring):
	""" 
	stdstring(pystring)

	Convert a Python string to a bytes object which is automatically coerced to std::string.

	Parameters
	----------
	pystring : str
		Input python string.

	Returns
	-------
	stdstring
		Python bytes string.
	"""
	return pystring.encode("utf-8")

def pystring(stdstring):
	""" 
	pystring(stdstring)

	Convert a std::string (= python byte string) to a normal Python string.

	Parameters
	----------
	stdstring : str
		Input python byte string.

	Returns
	-------
	pystring
		Python string.
	"""
	return stdstring.decode("utf-8")


cdef get_dtype(element_t* _=NULL):
	"""
	Infer the numpy dtype from a fused cython type.
	"""
	if element_t is float:
		return np.float32
	elif element_t is double:
		return np.float64
	elif element_t is int:
		return np.int32
	elif element_t is long:
		return np.int64
	else:
		raise TypeError


cdef asarray_1d(vector[element_t]* vec):
	"""
	Convert a vector to a one-dimensional array.

	Parameters
	----------
	vec : vector[element_t]
		Vector representing a one-dimensional array.

	Returns
	-------
	np.ndarray
	"""
	cdef:
		element_t* target

	values = np.empty(vec.size(), get_dtype[element_t]())
	# ctypes.data instead of a typed memoryview: those are not available in the limited API.
	target = <element_t*><size_t>values.ctypes.data
	iterator = vec.begin()
	while iterator != vec.end():
		target[0] = dereference(iterator)
		preincrement(iterator)
		preincrement(target)

	return values


cdef asarray_2d(vector[vector[element_t]]* nested):
	"""
	Convert nested vectors to a two-dimensional array.

	Parameters
	----------
	nested : vector[vector[element_t]]
		Nested vectors representing a two-dimensional array.

	Returns
	-------
	np.ndarray
	"""
	cdef:
		element_t* target
		size_t num_rows, num_cols

	# Return an empty matrix if there are no rows.
	num_rows = nested.size()
	if num_rows == 0:
		return np.empty((num_rows, num_rows), get_dtype[element_t]())

	# Allocate memory.
	row_iterator = nested.begin()
	num_cols = dereference(row_iterator).size()
	values = np.empty(num_rows * num_cols, get_dtype[element_t]())

	# Populate the memory.
	target = <element_t*><size_t>values.ctypes.data
	while row_iterator != nested.end():
		row = dereference(row_iterator)
		iterator = row.begin()
		while iterator != row.end():
			target[0] = dereference(iterator)
			preincrement(iterator)
			preincrement(target)
		preincrement(row_iterator)
	return np.reshape(values, (num_rows, num_cols))

cdef maybe_asarray_1d(vector[element_t]* vec, asarray):
	return asarray_1d[element_t](vec) if asarray else dereference(vec)

cdef maybe_asarray_2d(vector[vector[element_t]]* nested, asarray):
	return asarray_2d[element_t](nested) if asarray else dereference(nested)

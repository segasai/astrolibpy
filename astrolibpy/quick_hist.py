# Copyright (C) 2009-2026 Sergey Koposov
# This file is part of astrolibpy
#
#  astrolibpy is free software: you can redistribute it and/or modify
#  it under the terms of the GNU General Public License as published by
#  the Free Software Foundation, either version 3 of the License, or
#  (at your option) any later version.
#
# astrolibpy is distributed in the hope that it will be useful,
#  but WITHOUT ANY WARRANTY; without even the implied warranty of
#  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
#  GNU General Public License for more details.
#
#  You should have received a copy of the GNU General Public License
#  along with astrolibpy.  If not, see <http://www.gnu.org/licenses/>.

import numpy as np


def quick_hist(arrs, range=None, nbins=None, weights=None, getPos=False):
    """
 N-dimensional histogram routine.
 Example:
 > xs=np.random.uniform(size=100); ys= np.random.uniform(size=100)
 > hh = quick_hist((xs,ys), range=[(0,1),(0,1)], nbins=[20,10])
 Arguments:
   arr -- tuple of N-arrays
   range -- list of tuples of ranges
   nbins -- list of numbers of bins
 Keywords:
   weights -- weighting for the histogram
   getPos -- return the 1D vector of the positions within the histogram
         (-1 if the point is outside the range)
 """
    nd = len(arrs)
    if range is None:
        range = [(a.min(), a.max()) for a in arrs]
    if nbins is None:
        nbins = [10] * nd

    if len(nbins) != nd:
        raise ValueError('The array of nbins MUST have the same length as the'
                         'number of input data vectors')
    if len(range) != nd:
        raise ValueError('The array of ranges MUST have the same length'
                         'as the number of input data vectors')

    nx = arrs[0].size
    for curarr in arrs:
        if (curarr.size) != nx:
            raise ValueError('All the input arrays MUST have the same length!')
    if weights is not None:
        if (weights.size) != nx:
            raise ValueError('The weights array MUST have the same length as'
                             ' the input arrays')
    nbins = [int(_tmp) for _tmp in nbins]

    # flat (row-major) bin index of every point; bins include the left edge
    # and exclude the right one; points outside the range (or NaN) are dropped
    pos = np.zeros(nx, dtype=np.int64)
    good = np.ones(nx, dtype=bool)
    for cur_arr, (r0, r1), nb in zip(arrs, range, nbins):
        cur_pos = np.floor((np.asarray(cur_arr, dtype=np.float64) - r0) *
                           (nb / (r1 - r0)))
        good &= (cur_pos >= 0) & (cur_pos < nb)
        pos = pos * nb + np.where(good, cur_pos, 0).astype(np.int64)
    res = np.bincount(pos[good],
                      weights=None if weights is None else weights[good],
                      minlength=int(np.prod(nbins)))
    # bincount returns ints for empty input even with weights
    res = res.astype(np.int64 if weights is None else np.float64,
                     copy=False).reshape(nbins)
    if not getPos:
        return res
    return res, np.where(good, pos, -1)

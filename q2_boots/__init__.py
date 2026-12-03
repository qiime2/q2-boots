# flake8: noqa
# ----------------------------------------------------------------------------
# Copyright (c) 2024, Caporaso Lab (https://cap-lab.bio).
#
# Distributed under the terms of the Modified BSD License.
#
# The full license is in the file LICENSE, distributed with this software.
# ----------------------------------------------------------------------------

from ._resample import resample
from ._resampled import Resampled
from ._alpha import alpha, alpha_average, alpha_resampled
from ._beta import beta, beta_average, beta_resampled
from ._core_metrics import core_metrics
from ._kmer_diversity import kmer_diversity, resample_kmers

try:
    from ._version import __version__
except ModuleNotFoundError:
    __version__ = '0.0.0+notfound'

__all__ = ['Resampled',
           'resample',
           'alpha_average',
           'alpha_resampled',
           'alpha',
           'beta_average',
           'beta_resampled',
           'beta',
           'core_metrics',
           'resample_kmers',
           'kmer_diversity']

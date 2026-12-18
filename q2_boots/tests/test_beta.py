# ----------------------------------------------------------------------------
# Copyright (c) 2024, Caporaso Lab (https://cap-lab.bio).
#
# Distributed under the terms of the Modified BSD License.
#
# The full license is in the file LICENSE, distributed with this software.
# ----------------------------------------------------------------------------

from unittest import TestCase, main

import pandas as pd
import numpy.testing as npt
import qiime2

import skbio

from qiime2.plugin.testing import TestPluginBase
from q2_types.distance_matrix import DistanceMatrix, LSMatFormat
from rachis import Coord, ForEach
from rachis.plugin.util import transform

from q2_boots import Resampled, beta_average
from q2_boots._beta import _per_cell_average, _medoid


class BetaAverageTests(TestPluginBase):
    package = 'q2_boots'

    def setUp(self):
        super().setUp()
        self.a = skbio.DistanceMatrix([[0, 2, 99],
                                       [2, 0, 1],
                                       [99, 1, 0]], ids=('S1', 'S2', 'S3'))
        self.b = skbio.DistanceMatrix([[0, 4, 1],
                                       [4, 0, 2],
                                       [1, 2, 0]], ids=('S1', 'S2', 'S3'))
        self.c = skbio.DistanceMatrix([[0, 6, 2],
                                       [6, 0, 3],
                                       [2, 3, 0]], ids=('S1', 'S2', 'S3'))
        axis = self.plugin.axes[
            Resampled[DistanceMatrix], ForEach['iteration']
        ].axis
        self.dms = self._resampled_matrices(axis, self.a, self.b, self.c)
        self.single_dm = self._resampled_matrices(axis, self.a)
        self.repeated_dms = self._resampled_matrices(axis, *([self.a] * 4))

    @staticmethod
    def _resampled_matrices(axis, *matrices):
        return axis.write(
            (Coord(iteration=i), transform(matrix, to_type=LSMatFormat))
            for i, matrix in enumerate(matrices)
        )

    def test_non_metric_median(self):
        observed = beta_average(self.dms, "non-metric-median")
        exp = skbio.DistanceMatrix([[0.0, 4.0, 2.0],
                                    [4.0, 0.0, 2.0],
                                    [2.0, 2.0, 0.0]], ids=('S1', 'S2', 'S3'))

        self.assertEqual(observed, exp)

        self.assertEqual(beta_average(self.single_dm, "non-metric-median"),
                         self.a)
        self.assertEqual(beta_average(self.repeated_dms, "non-metric-median"),
                         self.a)

    def test_non_metric_mean(self):
        observed = beta_average(self.dms, "non-metric-mean")
        exp = skbio.DistanceMatrix([[0.0, 4.0, 34.0],
                                    [4.0, 0.0, 2.0],
                                    [34.0, 2.0, 0.0]], ids=('S1', 'S2', 'S3'))

        self.assertEqual(observed, exp)

        self.assertEqual(beta_average(self.single_dm, "non-metric-mean"),
                         self.a)
        self.assertEqual(beta_average(self.repeated_dms, "non-metric-mean"),
                         self.a)

    def test_medoid(self):
        observed = beta_average(self.dms, "medoid")
        exp = skbio.DistanceMatrix([[0, 6, 2],
                                    [6, 0, 3],
                                    [2, 3, 0]], ids=('S1', 'S2', 'S3'))

        self.assertEqual(observed, exp)

        self.assertEqual(beta_average(self.single_dm, "medoid"), self.a)
        self.assertEqual(beta_average(self.repeated_dms, "medoid"), self.a)

    def test_invalid(self):
        with self.assertRaisesRegex(ValueError, "Unknown average method.*xyz"):
            beta_average(self.dms, "xyz")


class BetaAverageHelperTests(TestCase):

    def setUp(self):
        super().setUp()
        self.a = skbio.DistanceMatrix([[0, 2, 99],
                                       [2, 0, 1],
                                       [99, 1, 0]], ids=('S1', 'S2', 'S3'))
        self.b = skbio.DistanceMatrix([[0, 4, 1],
                                       [4, 0, 2],
                                       [1, 2, 0]], ids=('S1', 'S2', 'S3'))
        self.c = skbio.DistanceMatrix([[0, 6, 2],
                                       [6, 0, 3],
                                       [2, 3, 0]], ids=('S1', 'S2', 'S3'))
        self.dms = [self.a, self.b, self.c]

    def test_per_cell_median(self):
        observed = _per_cell_average(self.dms, 'median')
        exp = skbio.DistanceMatrix([[0.0, 4.0, 2.0],
                                    [4.0, 0.0, 2.0],
                                    [2.0, 2.0, 0.0]], ids=('S1', 'S2', 'S3'))

        self.assertEqual(observed, exp)

    def test_per_cell_mean(self):
        observed = _per_cell_average(self.dms, 'mean')
        exp = skbio.DistanceMatrix([[0.0, 4.0, 34.0],
                                    [4.0, 0.0, 2.0],
                                    [34.0, 2.0, 0.0]], ids=('S1', 'S2', 'S3'))

        self.assertEqual(observed, exp)

    def test_medoid(self):
        observed = _medoid(self.dms)
        self.assertEqual(observed, self.c)

    def test_medoid_identical(self):
        observed = _medoid([self.c, self.c, self.c])
        self.assertEqual(observed, self.c)

    def test_medoid_single(self):
        observed = _medoid([self.c])
        self.assertEqual(observed, self.c)

    def test_medoid_all_matrices_same_distance(self):
        a = skbio.DistanceMatrix([[0, 1, 2],
                                  [1, 0, 1],
                                  [2, 1, 0]], ids=('S1', 'S2', 'S3'))
        b = skbio.DistanceMatrix([[0, 2, 1],
                                  [2, 0, 1],
                                  [1, 1, 0]], ids=('S1', 'S2', 'S3'))
        c = skbio.DistanceMatrix([[0, 1, 1],
                                  [1, 0, 2],
                                  [1, 2, 0]], ids=('S1', 'S2', 'S3'))

        dms = [a, b, c]
        observed = _medoid(dms)
        self.assertEqual(observed, a)

    def test_medoid_empty(self):
        with self.assertRaisesRegex(
                ValueError, 'No distance matrices provided.'):
            _ = _medoid([])

    def test_medoid_mismatched_ids(self):
        d = skbio.DistanceMatrix([[0, 6, 2],
                                  [6, 0, 3],
                                  [2, 3, 0]], ids=('S0', 'S1', 'S2'))
        dms = [self.a, self.b, d]

        with self.assertRaisesRegex(
                ValueError, 'Not all distance matrices share the same ids.'):
            _ = _medoid(dms)

    def test_medoid_misshapen(self):
        d = skbio.DistanceMatrix([[0, 6, 2, 4],
                                  [6, 0, 3, 2],
                                  [2, 3, 0, 3],
                                  [4, 2, 3, 0]], ids=('S1', 'S2', 'S3', 'S4'))
        dms = [self.a, self.b, d]

        with self.assertRaisesRegex(
                ValueError, 'Not all distance matrices are the same size.'):
            _ = _medoid(dms)


class BetaResampledTests(TestPluginBase):

    package = 'q2_boots'

    def setUp(self):
        super().setUp()
        self.resample = self.plugin.pipelines['resample']
        self.beta_resampled = self.plugin.methods['beta_resampled']

        table1 = pd.DataFrame(data=[[1, 1], [0, 4]],
                              columns=['F1', 'F2'],
                              index=['S1', 'S2'])
        self.table1 = qiime2.Artifact.import_data(
            "FeatureTable[Frequency]", table1, view_type=pd.DataFrame
        )

    def _beta_on_draws(self, metric, n, replacement, phylogeny=None):
        tables, = self.resample(
            self.table1, sampling_depth=2, n=n, replacement=replacement,
            random_seed=123,
        )
        matrices, = self.beta_resampled(tables, metric, phylogeny=phylogeny)
        return matrices

    def test_beta_resampled_requires_phylogeny(self):
        with self.assertRaisesRegex(
            RuntimeError, 'requires a phylogenetic tree'
        ):
            self._beta_on_draws('weighted_unifrac', n=1, replacement=False)

    def test_beta_resampled_w_replacement(self):
        # At a sampling depth of 2, with self.table1, and when sampling with
        # replacement, there are three possible Jaccard distance matrices.
        # Confirm that we see each of these at least once and no others.
        observed = self._beta_on_draws('jaccard', n=100, replacement=True)
        coords = list(observed.coords('iteration'))
        self.assertEqual(len(coords), 100)

        possible_dm1 = skbio.DistanceMatrix([[0, 0.5], [0.5, 0]],
                                            ids=['S1', 'S2'])
        possible_dm2 = skbio.DistanceMatrix([[0, 1.0], [1.0, 0]],
                                            ids=['S1', 'S2'])
        possible_dm3 = skbio.DistanceMatrix([[0, 0.0], [0.0, 0]],
                                            ids=['S1', 'S2'])
        count_possible_dm1_observed = 0
        count_possible_dm2_observed = 0
        count_possible_dm3_observed = 0
        count_other_dm_observed = 0

        for coord in coords:
            o = observed.view(skbio.DistanceMatrix, **coord)
            if o == possible_dm1:
                count_possible_dm1_observed += 1
            elif o == possible_dm2:
                count_possible_dm2_observed += 1
            elif o == possible_dm3:
                count_possible_dm3_observed += 1
            else:
                count_other_dm_observed += 1
        self.assertTrue(count_possible_dm1_observed > 0)
        self.assertTrue(count_possible_dm2_observed > 0)
        self.assertTrue(count_possible_dm3_observed > 0)
        self.assertEqual(count_other_dm_observed, 0)

    def test_beta_resampled_wo_replacement(self):
        # At a sampling depth of 2, with self.table1, and when sampling without
        # replacement, there is only one possible Jaccard distance matrix.
        # Confirm that we only ever see that distance matrix.
        expected = skbio.DistanceMatrix([[0, 0.5], [0.5, 0]], ids=['S1', 'S2'])

        observed = self._beta_on_draws('jaccard', n=3, replacement=False)
        coords = list(observed.coords('iteration'))
        self.assertEqual(len(coords), 3)
        for coord in coords:
            self.assertEqual(observed.view(skbio.DistanceMatrix, **coord),
                             expected)

    def test_beta_resampled_phylogenetic(self):
        # At a sampling depth of 2, with self.table1, and when sampling without
        # replacement, there is only one possible unweighted UniFrac distance
        # matrix. Confirm that we only ever see that distance matrix.
        phylogeny = skbio.TreeNode.read(["((F1:1.0,F2:1.0):2.0);"])
        phylogeny = qiime2.Artifact.import_data(
            "Phylogeny[Rooted]", phylogeny)
        expected = skbio.DistanceMatrix([[0, 0.25], [0.25, 0]],
                                        ids=['S1', 'S2'])

        observed = self._beta_on_draws(
            'unweighted_unifrac', n=3, replacement=False, phylogeny=phylogeny,
        )
        coords = list(observed.coords('iteration'))
        self.assertEqual(len(coords), 3)
        for coord in coords:
            o = observed.view(skbio.DistanceMatrix, **coord)
            self.assertEqual(o.ids, expected.ids)
            # Floating point error seemingly induced by going from
            # unifrac_binaries=1.4 to unifrac_binaries=1.5 made this necessary
            npt.assert_allclose(o.data, expected.data)


class BetaTests(TestPluginBase):

    package = 'q2_boots'

    def setUp(self):
        super().setUp()
        self.beta_pipeline = self.plugin.pipelines['beta']

        table1 = pd.DataFrame(data=[[1, 1], [0, 4]],
                              columns=['F1', 'F2'],
                              index=['S1', 'S2'])
        self.table1 = qiime2.Artifact.import_data(
            "FeatureTable[Frequency]", table1, view_type=pd.DataFrame)

    def test_beta_from_resampled_tables(self):
        resample = self.plugin.pipelines['resample']
        tables, = resample(self.table1, sampling_depth=2, n=3,
                           replacement=False, random_seed=123)

        observed, = self.beta_pipeline(tables, 'jaccard',
                                       average_method='non-metric-mean')

        expected = skbio.DistanceMatrix([[0, 0.5], [0.5, 0]], ids=['S1', 'S2'])
        self.assertEqual(observed.view(skbio.DistanceMatrix), expected)

    def test_beta_requires_sampling_parameters_for_feature_table(self):
        with self.assertRaisesRegex(
                ValueError, 'are required when resampling'):
            self.beta_pipeline(self.table1, 'jaccard')

    def test_beta_w_replacement(self):
        # At a sampling depth of 2, with self.table1, and when sampling with
        # replacement, there are three possible Jaccard distance matrices.
        # Confirm the average is in range with all averaging methods.
        observed, = self.beta_pipeline(table=self.table1,
                                       metric='jaccard',
                                       sampling_depth=2,
                                       n=10,
                                       average_method='medoid',
                                       replacement=True)
        observed = observed.view(skbio.DistanceMatrix)
        self.assertTrue(observed[('S1', 'S2')] in [0.0, 0.5, 1.0],
                        msg=(f"Medoid value ({observed[('S1', 'S2')]}) is "
                             "not equal to 0.0, 0.5, or 1.0."))

        observed, = self.beta_pipeline(table=self.table1,
                                       metric='jaccard',
                                       sampling_depth=2,
                                       n=3,
                                       average_method='non-metric-median',
                                       replacement=True)
        observed = observed.view(skbio.DistanceMatrix)
        # because n is odd, we should always observe an actual distance
        # between S1 and S2 as the median (as opposed to the mean of two
        # actual values)
        self.assertTrue(observed[('S1', 'S2')] in [0.0, 0.5, 1.0],
                        msg=(f"Median value ({observed[('S1', 'S2')]}) is "
                             "not equal to 0.0, 0.5 or 1.0."))

        observed, = self.beta_pipeline(table=self.table1,
                                       metric='jaccard',
                                       sampling_depth=2,
                                       n=4,
                                       average_method='non-metric-mean',
                                       replacement=True,
                                       random_seed=123)
        observed = observed.view(skbio.DistanceMatrix)
        self.assertTrue(0.0 < observed[('S1', 'S2')] < 1.0,
                        msg=(f"Mean value ({observed[('S1', 'S2')]}) is "
                             "not in range to (0.0, 1.0)."))

    def test_beta_wo_replacement(self):
        # At a sampling depth of 2, with self.table1, and when sampling without
        # replacement, there is only one possible Jaccard distance matrix.
        # Confirm that we see it with all averaging methods.
        expected = skbio.DistanceMatrix([[0, 0.5], [0.5, 0]], ids=['S1', 'S2'])

        observed, = self.beta_pipeline(table=self.table1,
                                       metric='jaccard',
                                       sampling_depth=2,
                                       n=3,
                                       average_method='medoid',
                                       replacement=False)
        observed = observed.view(skbio.DistanceMatrix)
        self.assertEqual(observed, expected)

        observed, = self.beta_pipeline(table=self.table1,
                                       metric='jaccard',
                                       sampling_depth=2,
                                       n=3,
                                       average_method='non-metric-median',
                                       replacement=False)
        observed = observed.view(skbio.DistanceMatrix)
        self.assertEqual(observed, expected)

        observed, = self.beta_pipeline(table=self.table1,
                                       metric='jaccard',
                                       sampling_depth=2,
                                       n=3,
                                       average_method='non-metric-mean',
                                       replacement=False)
        observed = observed.view(skbio.DistanceMatrix)
        self.assertEqual(observed, expected)

    def test_invalid(self):
        with self.assertRaisesRegex(
            ValueError, 'requires a phylogenetic tree'
                ):
            self.beta_pipeline(table=self.table1,
                               metric='weighted_unifrac',
                               sampling_depth=1,
                               n=1,
                               average_method='medoid',
                               replacement=False)

        with self.assertRaisesRegex(TypeError, 'xyz'):
            self.beta_pipeline(table=self.table1,
                               metric='jaccard',
                               sampling_depth=1,
                               n=1,
                               average_method='xyz',
                               replacement=False)


if __name__ == "__main__":
    main()

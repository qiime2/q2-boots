# ----------------------------------------------------------------------------
# Copyright (c) 2024, Caporaso Lab (https://cap-lab.bio).
#
# Distributed under the terms of the Modified BSD License.
#
# The full license is in the file LICENSE, distributed with this software.
# ----------------------------------------------------------------------------

import pandas as pd
import pandas.testing as pdt
from skbio import TreeNode

import qiime2
from qiime2.plugin.testing import TestPluginBase
from q2_types.sample_data import (
    AlphaDiversity, AlphaDiversityFormat, SampleData,
)
from rachis import Coord, ForEach
from rachis.plugin.util import transform

from q2_boots import Resampled, alpha_average


class AlphaAverageTests(TestPluginBase):
    package = 'q2_boots'

    def setUp(self):
        super().setUp()
        axis = self.plugin.axes[
            Resampled[SampleData[AlphaDiversity]], ForEach['iteration']
        ].axis
        vectors = (
            pd.Series([1., 200.], index=['S1', 'S2'], name='x'),
            pd.Series([300., 3.], index=['S2', 'S1'], name='x'),
            pd.Series([900., 3000.], index=['S1', 'S2'], name='x'),
        )
        self.vectors = axis.write(
            (Coord(iteration=i),
             transform(vector, to_type=AlphaDiversityFormat))
            for i, vector in enumerate(vectors)
        )

    def test_median(self):
        observed = alpha_average(self.vectors, average_method='median')
        expected = pd.Series([3., 300.,], index=['S1', 'S2'], name='x')
        pdt.assert_series_equal(observed, expected)

    def test_mean(self):
        observed = alpha_average(self.vectors, average_method='mean')
        expected = pd.Series([904./3, 3500./3,],
                             index=['S1', 'S2'],
                             name='x')
        pdt.assert_series_equal(observed, expected)

    def test_invalid_average_method(self):
        with self.assertRaisesRegex(KeyError, "'w'.*'median' and 'mean'"):
            alpha_average(self.vectors, average_method='w')


class AlphaResampledTests(TestPluginBase):
    package = 'q2_boots'

    def setUp(self):
        super().setUp()
        self.resample = self.plugin.pipelines['resample']
        self.alpha_resampled = self.plugin.methods['alpha_resampled']

    def _resample_and_measure(self, table, sampling_depth, metric, n,
                              replacement, phylogeny=None):
        draws, = self.resample(table, sampling_depth=sampling_depth, n=n,
                               replacement=replacement, random_seed=123)
        return self.alpha_resampled(draws, metric=metric, phylogeny=phylogeny)

    def test_alpha_resampled_w_replacement(self):
        table1 = pd.DataFrame(data=[[1, 1], [0, 4]],
                              columns=['F1', 'F2'],
                              index=['S1', 'S2'])
        table1 = qiime2.Artifact.import_data(
            "FeatureTable[Frequency]", table1, view_type=pd.DataFrame
        )

        # at a sampling depth of 1, with table1 as input, there is one possible
        # outcome. confirm that we observe it.
        observed, = self._resample_and_measure(
            table=table1, sampling_depth=1, metric='observed_features', n=4,
            replacement=True)
        self.assertEqual(len(list(observed.coords('iteration'))), 4)

        expected_series = pd.Series([1, 1],
                                    index=['S1', 'S2'],
                                    name='observed_features')
        for coord in observed.coords('iteration'):
            observed_series = observed.view(pd.Series, **coord)
            pdt.assert_series_equal(observed_series, expected_series)

        # at a sampling depth of 2, with table1 as input and sampling with
        # replacement, there are two possible outcomes. confirm that in 10
        # iterations each is observed at least once and no other outputs are
        # observed.
        observed, = self._resample_and_measure(
            table=table1, sampling_depth=2, metric='observed_features', n=10,
            replacement=True)
        self.assertEqual(len(list(observed.coords('iteration'))), 10)

        possible_series1 = pd.Series([1, 1],
                                     index=['S1', 'S2'],
                                     name='observed_features')
        possible_series2 = pd.Series([2, 1],
                                     index=['S1', 'S2'],
                                     name='observed_features')
        count_possible_series1_observed = 0
        count_possible_series2_observed = 0
        other_series_observed = False
        for coord in observed.coords('iteration'):
            observed_series = observed.view(pd.Series, **coord)
            if observed_series.equals(possible_series1):
                count_possible_series1_observed += 1
            elif observed_series.equals(possible_series2):
                count_possible_series2_observed += 1
            else:
                other_series_observed = True
        self.assertTrue(count_possible_series1_observed > 0)
        self.assertTrue(count_possible_series2_observed > 0)
        self.assertFalse(other_series_observed)

    def test_alpha_resampled_wo_replacement(self):
        table1 = pd.DataFrame(data=[[1, 1], [0, 4]],
                              columns=['F1', 'F2'],
                              index=['S1', 'S2'])
        table1 = qiime2.Artifact.import_data(
            "FeatureTable[Frequency]", table1, view_type=pd.DataFrame
        )

        # at a sampling depth of 2, with table1 as input and sampling without
        # replacement, there is one possible outcome. confirm that we always
        # observe it.
        observed, = self._resample_and_measure(
            table=table1, sampling_depth=2, metric='observed_features', n=3,
            replacement=False)
        self.assertEqual(len(list(observed.coords('iteration'))), 3)

        expected_series = pd.Series([2, 1],
                                    index=['S1', 'S2'],
                                    name='observed_features')
        for coord in observed.coords('iteration'):
            observed_series = observed.view(pd.Series, **coord)
            pdt.assert_series_equal(observed_series, expected_series)

    def test_alpha_resampled_phylogenetic(self):
        table1 = pd.DataFrame(data=[[1, 1], [0, 4]],
                              columns=['F1', 'F2'],
                              index=['S1', 'S2'])
        table1 = qiime2.Artifact.import_data(
            "FeatureTable[Frequency]", table1, view_type=pd.DataFrame
        )
        phylogeny = TreeNode.read(["((F1:1.0,F2:1.0):2.0);"])
        phylogeny = qiime2.Artifact.import_data(
            "Phylogeny[Rooted]", phylogeny)

        # at a sampling depth of 2, with table1 as input and sampling without
        # replacement, there is one possible outcome. confirm that we always
        # observe it.
        observed, = self._resample_and_measure(
            table=table1, sampling_depth=2, metric='faith_pd', n=3,
            replacement=False, phylogeny=phylogeny)
        self.assertEqual(len(list(observed.coords('iteration'))), 3)

        expected_series = pd.Series([4, 3],
                                    index=['S1', 'S2'],
                                    name='faith_pd')
        for coord in observed.coords('iteration'):
            observed_series = observed.view(pd.Series, **coord)
            pdt.assert_series_equal(observed_series, expected_series)

    def test_alpha_resampled_invalid_metric(self):
        table1 = pd.DataFrame(data=[[1, 1], [0, 4]],
                              columns=['F1', 'F2'],
                              index=['S1', 'S2'])
        table1 = qiime2.Artifact.import_data(
            "FeatureTable[Frequency]", table1, view_type=pd.DataFrame
        )

        draws, = self.resample(table1, sampling_depth=2, n=1,
                               replacement=False)
        with self.assertRaisesRegex(TypeError, "xyz"):
            self.alpha_resampled(draws, metric='xyz')


class AlphaTests(TestPluginBase):
    package = 'q2_boots'

    def setUp(self):
        super().setUp()
        self.alpha_pipeline = self.plugin.pipelines['alpha']

    def test_alpha_with_resampled_table(self):
        counts = pd.DataFrame([[1, 1], [0, 4]], columns=['F1', 'F2'],
                              index=['S1', 'S2'])
        table = qiime2.Artifact.import_data('FeatureTable[Frequency]', counts)
        resample = self.plugin.pipelines['resample']
        draws, = resample(table, sampling_depth=2, n=3, replacement=False)
        expected = pd.Series([2., 1.], index=['S1', 'S2'],
                             name='observed_features')

        for kwargs in ({}, {'random_seed': 123}):
            with self.subTest(**kwargs):
                observed, = self.alpha_pipeline(
                    draws, metric='observed_features', **kwargs,
                )
                pdt.assert_series_equal(observed.view(pd.Series), expected)

    def test_alpha_requires_resampling_parameters_for_a_feature_table(self):
        counts = pd.DataFrame([[1, 1]], columns=['F1', 'F2'], index=['S1'])
        table = qiime2.Artifact.import_data('FeatureTable[Frequency]', counts)

        with self.assertRaisesRegex(ValueError,
                                    'sampling_depth, n, and replacement'):
            self.alpha_pipeline(table, metric='observed_features')
        with self.assertRaisesRegex(ValueError, '_pd requires a phy'):
            self.alpha_pipeline(table, metric='faith_pd')

    def test_alpha_w_replacement(self):
        table1 = pd.DataFrame(data=[[1, 1], [0, 4]],
                              columns=['F1', 'F2'],
                              index=['S1', 'S2'])
        table1 = qiime2.Artifact.import_data(
            "FeatureTable[Frequency]", table1, view_type=pd.DataFrame
        )

        # at a sampling depth of 1, with table1 as input, there is one possible
        # outcome. confirm that we observe it.
        observed, = self.alpha_pipeline(
            table=table1, sampling_depth=1, metric='observed_features', n=10,
            replacement=True)
        observed_series = observed.view(pd.Series)

        expected_series = pd.Series([1., 1.],
                                    index=['S1', 'S2'],
                                    name='observed_features')
        pdt.assert_series_equal(observed_series, expected_series)

        # at a sampling depth of 2, with table1 as input, sampling with
        # replacement, and averaging with median, there are two possible
        # outcomes for S1 and one possible outcome for S2. confirm that in 9
        # iterations we observe one of the possible values for S1 and the
        # expected value for S2
        observed, = self.alpha_pipeline(
            table=table1, sampling_depth=2, metric='observed_features',
            n=9, replacement=True)
        observed_series = observed.view(pd.Series)
        # note that because n is an odd number, the median for S1 will always
        # be one of the actual values that were observed (as opposed to
        # possibly being 1.5, if n was an even number).
        self.assertTrue(observed_series['S1'] == 1.0 or
                        observed_series['S1'] == 2.0)
        self.assertEqual(observed_series['S2'], 1.0)

        # at a sampling depth of 2, with table1 as input, sampling with
        # replacement, and averaging with mean, there are many possible
        # outcomes for S1 and one possible outcome for S2. confirm that in
        # 10 iterations S1 is always in the expected range and S2 always has
        # the expected value
        observed, = self.alpha_pipeline(
            table=table1, sampling_depth=2, metric='observed_features',
            n=10, replacement=True, average_method='mean', random_seed=123)
        observed_series = observed.view(pd.Series)
        # note that b/c these are <, not <=, we know that identical tables
        # were not always obtained from the resampling step
        self.assertTrue(1.0 < observed_series['S1'] < 2.0)
        self.assertEqual(observed_series['S2'], 1.0)

    def test_alpha_wo_replacement(self):
        table1 = pd.DataFrame(data=[[1, 1], [0, 4]],
                              columns=['F1', 'F2'],
                              index=['S1', 'S2'])
        table1 = qiime2.Artifact.import_data(
            "FeatureTable[Frequency]", table1, view_type=pd.DataFrame
        )

        # at a sampling depth of 1, with table1 as input, there is one possible
        # outcome. confirm that we observe it.
        observed, = self.alpha_pipeline(
            table=table1, sampling_depth=1, metric='observed_features', n=3,
            replacement=False)
        observed_series = observed.view(pd.Series)

        expected_series = pd.Series([1., 1.],
                                    index=['S1', 'S2'],
                                    name='observed_features')
        pdt.assert_series_equal(observed_series, expected_series)

        # at a sampling depth of 2, with table1 as input, sampling without
        # replacement and averaging with median, there is one possible outcome.
        # confirm that we observe it.
        observed, = self.alpha_pipeline(
            table=table1, sampling_depth=2, metric='observed_features',
            n=3, replacement=False)
        observed_series = observed.view(pd.Series)

        expected_series = pd.Series([2., 1.],
                                    index=['S1', 'S2'],
                                    name='observed_features')
        pdt.assert_series_equal(observed_series, expected_series)

        # at a sampling depth of 2, with table1 as input, sampling without
        # replacement, and averaging with mean, there is one possible outcome.
        # confirm that we observe it.
        observed, = self.alpha_pipeline(
            table=table1, sampling_depth=2, metric='observed_features',
            n=3, replacement=False, average_method='mean')
        observed_series = observed.view(pd.Series)

        expected_series = pd.Series([2., 1.],
                                    index=['S1', 'S2'],
                                    name='observed_features')
        pdt.assert_series_equal(observed_series, expected_series)

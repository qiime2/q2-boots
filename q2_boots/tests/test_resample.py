# ----------------------------------------------------------------------------
# Copyright (c) 2024, Caporaso Lab (https://cap-lab.bio).
#
# Distributed under the terms of the Modified BSD License.
#
# The full license is in the file LICENSE, distributed with this software.
# ----------------------------------------------------------------------------

import yaml
import pandas as pd

import qiime2
from qiime2.plugin.testing import TestPluginBase


def _table_views(tables):
    for coord in tables.coords('iteration'):
        yield tables.view(pd.DataFrame, **coord)


def _resampled_tables_equal(tables1, tables2):
    return (tuple(tables1.coords('iteration'))
            == tuple(tables2.coords('iteration'))
            and all(table1.equals(table2) for table1, table2 in
                    zip(_table_views(tables1), _table_views(tables2))))


def _contains_different_tables(tables):
    views = _table_views(tables)
    first = next(views)
    return any(not first.equals(table) for table in views)


class ResampleTests(TestPluginBase):
    package = 'q2_boots.tests'

    def setUp(self):
        super().setUp()
        self.resample_pipeline = self.plugin.pipelines['resample']

        table1 = pd.DataFrame(data=[[0, 1], [1, 1], [3, 2]],
                              columns=['F1', 'F2'],
                              index=['S1', 'S2', 'S3'])
        self.table_artifact1 = qiime2.Artifact.import_data(
            "FeatureTable[Frequency]", table1, view_type=pd.DataFrame
        )

        table2 = pd.DataFrame(data=[[0, 1, 1],
                                    [10, 10, 9],
                                    [30, 20, 9],
                                    [42, 42, 9]],
                              columns=['F1', 'F2', 'F3'],
                              index=['S1', 'S2', 'S3', 'S4'])
        self.table_artifact2 = qiime2.Artifact.import_data(
            "FeatureTable[Frequency]", table2, view_type=pd.DataFrame
        )

        table3 = pd.DataFrame(data=[[1, 1]],
                              columns=['F1', 'F2'],
                              index=['S1'])
        self.table_artifact3 = qiime2.Artifact.import_data(
            "FeatureTable[Frequency]", table3, view_type=pd.DataFrame
        )

    def test_resample_w_replacement_filters_samples(self):
        self._resample_filters_sample(replacement=True)

    def test_resample_wo_replacement_filters_samples(self):
        self._resample_filters_sample(replacement=False)

    def test_expected_sampling_depth_w_replacement(self):
        self._expected_sampling_depth(replacement=True)

    def test_expected_sampling_depth_wo_replacement(self):
        self._expected_sampling_depth(replacement=False)

    def test_expected_n_tables(self):
        obs_tables, = self.resample_pipeline(table=self.table_artifact1,
                                             sampling_depth=1,
                                             n=4,
                                             replacement=True)
        self.assertEqual(str(obs_tables.type),
                         'Resampled[FeatureTable[Frequency]]')
        self.assertEqual([coord.iteration for coord in
                          obs_tables.coords('iteration')], [0, 1, 2, 3])

        obs_tables, = self.resample_pipeline(table=self.table_artifact1,
                                             sampling_depth=1,
                                             n=2,
                                             replacement=True)
        self.assertEqual([coord.iteration for coord in
                          obs_tables.coords('iteration')], [0, 1])

    def test_w_replacement(self):
        obs_tables, = self.resample_pipeline(table=self.table_artifact3,
                                             sampling_depth=2,
                                             n=25,
                                             replacement=True)
        # if sampling with replacement from a sample with 2 unique features
        # that have one observation each, we should observe a resampled
        # table with only one feature 50% of the time. the probability of not
        # seeing a table with only one feature in 25 resample tables is ~1e-8,
        # so rare intermittent failure of this test is possible
        fewer_than_two_unique_features_ever_observed = False
        for obs_table in _table_views(obs_tables):
            if len(obs_table.columns) < 2:
                fewer_than_two_unique_features_ever_observed = True
        self.assertTrue(fewer_than_two_unique_features_ever_observed)

    def test_wo_replacement(self):
        obs_tables, = self.resample_pipeline(table=self.table_artifact3,
                                             sampling_depth=2,
                                             n=4,
                                             replacement=False)
        # if sampling with replacement from a sample with 2 unique features
        # that have one observation each, we should never observe a resampled
        # feature table with only one feature.
        exactly_two_features_always_observed = True
        for obs_table in _table_views(obs_tables):
            if len(obs_table.columns) != 2:
                exactly_two_features_always_observed = False
        self.assertTrue(exactly_two_features_always_observed)

    def test_rarefy_seed_cross_iteration(self):
        tables1, = self.resample_pipeline(table=self.table_artifact2,
                                          sampling_depth=1,
                                          n=10,
                                          replacement=True,
                                          random_seed=123)
        tables2, = self.resample_pipeline(table=self.table_artifact2,
                                          sampling_depth=1,
                                          n=10,
                                          replacement=True,
                                          random_seed=123)
        tables3, = self.resample_pipeline(table=self.table_artifact2,
                                          sampling_depth=1,
                                          n=10,
                                          replacement=True,
                                          random_seed=321)

        self.assertTrue(_resampled_tables_equal(tables1, tables2))
        self.assertFalse(_resampled_tables_equal(tables1, tables3))

        self.assertTrue(_contains_different_tables(tables1))
        self.assertTrue(_contains_different_tables(tables3))

    # This test is specifically to reproduce and show the fix for the issue
    # fixed in https://github.com/qiime2/q2-boots/pull/75.
    # Reproducing the issue requires the attempted reading of the action.yaml
    # in an Artifact affected by the bad value for random_seed shown in that PR
    # This test produces that behavior as directly as possible.
    def test_rarefy_yaml_regression(self):
        output = self.resample_pipeline(table=self.table_artifact2,
                                        sampling_depth=1,
                                        n=1,
                                        replacement=True)

        table = output.resampled_tables
        alias_path = table._archiver.provenance_dir / 'action' / 'action.yaml'
        with open(alias_path, 'r') as alias_fh:
            alias_yaml = yaml.safe_load(alias_fh)
            original_uuid = alias_yaml['action']['alias-of']

        original_action_yaml = (table._archiver.provenance_dir / 'artifacts' /
                                original_uuid / 'action' / 'action.yaml')
        with open(original_action_yaml) as original_fh:
            # This triggers the error indicated in the PR pre fix
            original_yaml = yaml.safe_load(original_fh)
        self.assertEqual(original_yaml['action']['action'], '_resample')

    # test helper functions
    def _expected_sampling_depth(self, replacement):
        obs_tables, = self.resample_pipeline(table=self.table_artifact2,
                                             sampling_depth=1,
                                             n=4,
                                             replacement=replacement)
        for obs_table in _table_views(obs_tables):
            self.assertEqual(list(obs_table.sum(axis=1)),
                             [1., 1., 1., 1.])

        obs_tables, = self.resample_pipeline(table=self.table_artifact2,
                                             sampling_depth=2,
                                             n=3,
                                             replacement=replacement)
        for obs_table in _table_views(obs_tables):
            self.assertEqual(list(obs_table.sum(axis=1)),
                             [2., 2., 2., 2.])

        obs_tables, = self.resample_pipeline(table=self.table_artifact2,
                                             sampling_depth=50,
                                             n=2,
                                             replacement=replacement)
        for obs_table in _table_views(obs_tables):
            self.assertEqual(list(obs_table.sum(axis=1)),
                             [50., 50.])

    def _resample_filters_sample(self, replacement):
        with self.assertRaisesRegex(
                ValueError, 'The resulting table is empty'):
            _ = self.resample_pipeline(table=self.table_artifact1,
                                       sampling_depth=6,
                                       n=1,
                                       replacement=replacement)

        obs_tables, = self.resample_pipeline(table=self.table_artifact1,
                                             sampling_depth=5,
                                             n=2,
                                             replacement=replacement)
        for obs_table in _table_views(obs_tables):
            sids = list(obs_table.index)
            self.assertEqual(sids, ['S3'])

        obs_tables, = self.resample_pipeline(table=self.table_artifact1,
                                             sampling_depth=2,
                                             n=2,
                                             replacement=replacement)
        for obs_table in _table_views(obs_tables):
            sids = list(obs_table.index)
            self.assertEqual(sids, ['S2', 'S3'])

        obs_tables, = self.resample_pipeline(table=self.table_artifact1,
                                             sampling_depth=1,
                                             n=2,
                                             replacement=replacement)
        for obs_table in _table_views(obs_tables):
            sids = list(obs_table.index)
            self.assertEqual(sids, ['S1', 'S2', 'S3'])

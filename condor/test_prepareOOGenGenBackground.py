"""Coverage and freeze guards for the dedicated GenGen campaign preparer."""
import copy
import json
from pathlib import Path
import tempfile
import unittest

from prepareOOGenGenBackground import (EXPECTED_EVENTS, EXPECTED_INPUTS, FAST_POOL,
                                       file_hashes, resources, validate_card,
                                       validate_inventory, validate_stage)


class GenGenPreparationChecks(unittest.TestCase):
    def inventory(self):
        rows = [dict(path=f'/source/{i}.root',entries=1) for i in range(EXPECTED_INPUTS)]
        rows[0]['entries'] = EXPECTED_EVENTS - EXPECTED_INPUTS + 1
        return dict(inputs=rows,source_entries=EXPECTED_EVENTS)

    def card(self):
        baseline = dict(DataType=['10'], McCorrelationType=['3'], MatchJets=['0'],
                        FilledHistograms=['31'], BackgroundMethods=['7'], Run3JetQA=['1'],
                        SkipCovarianceMatrix=['0'], CentralityBinEdges=['-1','0','30','50','90','100'],
                        MaxEventsPerFile=['0'], MixingFileList=['original.txt'],
                        MinPairTrackPt=['2'], WeightExponent=['1','2'])
        optimized = copy.deepcopy(baseline)
        optimized.update(FilledHistograms=['18'],Run3JetQA=['0'],SkipCovarianceMatrix=['1'],
                         MixingFileList=[FAST_POOL],MixingDonorIsPureBackground=['1'],MixingSeed=['12345'])
        return baseline, optimized

    @staticmethod
    def text(values):
        return ''.join(key + ' ' + ' '.join(value) + '\n' for key,value in values.items())

    def test_complete_unique_source_coverage_is_mandatory(self):
        good = self.inventory()
        paths = [row['path'] for row in good['inputs']]
        validate_inventory(good,paths)
        for mutate in (
                lambda m:m['inputs'].pop(),
                lambda m:m['inputs'][0].update(path=m['inputs'][1]['path']),
                lambda m:m['inputs'][0].update(entries=m['inputs'][0]['entries']-1),
                lambda m:m.update(source_entries=EXPECTED_EVENTS-1)):
            bad = copy.deepcopy(good)
            mutate(bad)
            with self.assertRaises(ValueError):
                validate_inventory(bad,[row['path'] for row in bad['inputs']])
        with self.assertRaises(ValueError):
            validate_inventory(good,list(reversed(paths)))

    def test_card_only_allows_reviewed_optimization(self):
        baseline, optimized = self.card()
        self.assertEqual(validate_card(self.text(optimized),baseline),optimized)
        for cache_mb in ('1','100','512','1024'):
            cached = {**optimized,'MixingTrackCacheMB':[cache_mb]}
            self.assertEqual(validate_card(self.text(cached),baseline),cached)
        for key,value in (('MaxEventsPerFile',['1000']),('BackgroundMethods',['3']),
                          ('McCorrelationType',['0']),('MinPairTrackPt',['0.5']),
                          ('MixingDonorIsPureBackground',['0']),('MixingFileList',['original.txt']),
                          ('MixingSeed',['0']),('MixingSeed',['-1']),('ExtraFlag',['1']),
                          ('MixingTrackCacheMB',['0']),('MixingTrackCacheMB',['1025'])):
            bad = copy.deepcopy(optimized)
            bad[key] = value
            with self.subTest(key=key,value=value),self.assertRaises(ValueError):
                validate_card(self.text(bad),baseline)

    def test_memory_cost_is_explicit(self):
        self.assertEqual(resources(3000,8000,28800)['request_cpus'],1)
        self.assertEqual(resources(3001,8000,28800)['request_cpus'],2)
        self.assertEqual(resources(6001,12000,28800)['request_cpus'],3)
        self.assertEqual(resources(3000,8000,28800)['job_flavour'],'workday')
        self.assertIsNone(resources(3000,8000,21600)['job_flavour'])
        for values in ((0,8000,28800),(3000,7999,28800),(3000,8000,0)):
            with self.assertRaises(ValueError):
                resources(*values)

    def test_runtime_hashes_include_executable_and_source_but_not_generated_cache(self):
        with tempfile.TemporaryDirectory() as name:
            root = Path(name)
            (root/'eecAnalysis').write_bytes(b'executable')
            (root/'eecAnalysis.cxx').write_text('source')
            (root/'campaign.json').write_text('{}')
            (root/'__pycache__').mkdir()
            (root/'__pycache__/worker.pyc').write_bytes(b'cache')
            before = file_hashes(root)
            self.assertEqual(set(before),{'eecAnalysis','eecAnalysis.cxx'})
            (root/'eecAnalysis.cxx').write_text('changed')
            self.assertNotEqual(file_hashes(root),before)
            (root/'linked').symlink_to(root/'eecAnalysis')
            with self.assertRaises(ValueError):
                file_hashes(root)

    def test_extra_card_is_rejected_before_smoke_or_external_actions(self):
        with tempfile.TemporaryDirectory() as name:
            stage = Path(name)
            group = dict(job_count=EXPECTED_INPUTS,analysis_tasks=EXPECTED_INPUTS,
                         cards_covered=2,application_throttle=False,source_entries=EXPECTED_EVENTS,
                         configuration_ids=['one','two'])
            manifest = dict(configurations=[dict(id='one'),dict(id='two')])
            (stage/'grouping.json').write_text(json.dumps(group))
            (stage/'manifest.json').write_text(json.dumps(manifest))
            with self.assertRaisesRegex(ValueError,'GenGen-only task coverage'):
                validate_stage(stage)


if __name__ == '__main__':
    unittest.main()

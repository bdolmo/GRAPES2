import json
from pathlib import Path
import tempfile
import unittest
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np
import pandas as pd

from modules import normalize, pca_denoise as pca, reference_panel as rp
from modules.identity import method_signature


class Sample(SimpleNamespace):
    def add(self,key,value):
        """
        Attach a named analysis attribute to the sample fixture.

        :param key: Field or column name to retrieve or update.
        :type key: str
        :param value: Value to inspect, convert or format.
        :type value: object

        :returns: None.
        :rtype: None
        """
        setattr(self,key,value)


class PcaBiasModeTests(unittest.TestCase):
    def frame(self,n=600):
        """
        Build or evaluate the frame fixture for the regression case.

        :param n: Number of entries to select or generate. Defaults to ``600``.
        :type n: int

        :returns: Constructed or evaluate the frame fixture for the regression case.
        :rtype: pandas.DataFrame
        """
        rng=np.random.default_rng(971)
        gc=rng.uniform(25,75,n)
        values=np.exp2(rng.normal(0,.25,n))
        df=pd.DataFrame({'chr':'chr1','start':np.arange(n)*1000,'end':np.arange(n)*1000+200,
                         'exon':[f'E{i}' for i in range(n)],'gc':gc,'map':100})
        for i,score in enumerate(np.linspace(-1,1,6)):
            df[f'R{i}']=np.rint(400*values*np.exp2(score*(gc-50)/90))
        df['case']=np.rint(400*values*np.exp2(1.2*(gc-50)/90))
        return df

    def test_pipeline_bypasses_gc_curve_in_pca_mode_and_invalidates_cache(self):
        """
        Verify pipeline bypasses gc curve in pca mode and invalidates cache.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory);frame=self.frame();raw=root/'raw.bed';bed=root/'targets.bed'
            frame.to_csv(raw,sep='\t',index=False)
            frame[['chr','start','end','exon']].to_csv(bed,sep='\t',index=False,header=False)
            samples=[Sample(name=n,ontarget_reads=100000) for n in ['case',*[f'R{i}' for i in range(6)]]]
            analysis={'bed':str(bed),'unified_raw_depth':str(raw),'output_name':'test','output_dir':directory,
                      'offtarget':False,'single_exon_cnv':False,
                      'experimental_pca':True,'max_target_cv':None}
            with patch.object(normalize,'gc_curve',side_effect=AssertionError('PCA mode ran GC correction')):
                normalize.launch_normalization(samples,analysis,{})
            actual=pd.read_csv(analysis['normalized_depth'],sep='\t')
            for name in frame.columns[6:]:
                expected=np.round(frame[name]/frame[name].median(),6)
                np.testing.assert_array_equal(actual[f'{name}_normalized_final'],expected)
            self.assertEqual(analysis['normalization_method'],'library_median_v1')
            self.assertEqual(method_signature(analysis)['normalization'],'library_median_v1')
            analysis['experimental_pca']=False
            with patch.object(normalize,'gc_curve',wraps=normalize.gc_curve) as fitted:
                normalize.launch_normalization(samples,analysis,{})
            self.assertTrue(fitted.called)
            self.assertEqual(analysis['normalization_method'],normalize.NORMALIZATION_METHOD)

    def test_reference_only_pca_learns_gc_bias_without_gc_correction(self):
        """
        Verify reference only pca learns gc bias without gc correction.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        frame=self.frame(1200)
        frame.loc[301,'case']=round(frame.loc[301,'case']*.5)
        frame.loc[701,'case']=round(frame.loc[701,'case']*1.5)
        with tempfile.TemporaryDirectory() as directory:
            path=Path(directory)/'raw.bed';frame.to_csv(path,sep='\t',index=False)
            samples=[Sample(name=n) for n in ['case',*[f'R{i}' for i in range(6)]]]
            with patch.object(normalize,'gc_curve',side_effect=AssertionError('Explicit GC correction')):
                scaled=normalize.normalize_exon_level(path,samples,[])
        refs=[f'R{i}_normalized_final' for i in range(6)]
        settings=pca.pca_settings({'experimental_pca':True,'pca_components':1})
        corrected,qc=pca.denoise_sample(scaled,'case_normalized_final',refs,scaled[refs].to_numpy(),settings)
        neutral=np.ones(len(frame),bool);neutral[[301,701]]=False
        raw=corrected.raw_log2_ratio.to_numpy();result=corrected.corrected_log2_ratio.to_numpy()
        self.assertLess(np.std(result[neutral]),np.std(raw[neutral])*.1)
        self.assertAlmostEqual(result[301],-1.,delta=.05)
        self.assertAlmostEqual(result[701],np.log2(1.5),delta=.05)
        self.assertNotIn('case_normalized_final',qc['reference_columns'])

    def test_panel_reconstruction_uses_raw_counts_not_cached_gc_depth(self):
        """
        Verify panel reconstruction uses raw counts not cached gc depth.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        frame=self.frame()
        names=[f'R{i}' for i in range(6)]
        table=frame[rp.META_COLUMNS].copy()
        for name in names:
            table[f'raw:{name}']=frame[name]
            table[f'norm:{name}']=999.  # stale GC depths must never be imported
        table['filter']='PASS'
        meta={'normalization':'old_gc_method','samples':[{'name':n,'sex':'Female','included':True} for n in names]}
        converted,newmeta=rp.library_scaled_panel(table,meta,[])
        for name in names:
            np.testing.assert_array_equal(converted[f'norm:{name}'],np.round(frame[name]/frame[name].median(),6))
        self.assertEqual(newmeta['normalization'],'library_median_v1')
        self.assertEqual(meta['normalization'],'old_gc_method')
        with self.assertRaisesRegex(ValueError,'raw reference-panel counts'):
            rp.library_scaled_panel(table.drop(columns=['raw:R0']),meta,[])

    def test_pca_panel_loading_accepts_raw_legacy_depths_but_checks_assay(self):
        """
        Verify pca panel loading accepts raw legacy depths but checks assay.

        :returns: None; failed expectations raise an assertion error.
        :rtype: None
        """
        from modules.utils import calculate_bed_md5
        frame=self.frame();names=[f'R{i}' for i in range(6)]
        table=frame[rp.META_COLUMNS].copy();table['filter']='PASS'
        for name in names:
            table[f'raw:{name}']=frame[name];table[f'norm:{name}']=999.
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory);bed=root/'targets.bed';panel=root/'panel.parquet'
            frame[['chr','start','end','exon']].to_csv(bed,sep='\t',header=False,index=False)
            meta={'format_version':rp.REFERENCE_FORMAT_VERSION,'genome_version':'hg19',
                  'processed_bed_md5':calculate_bed_md5(bed),'normalization':'old_gc_method',
                  'samples':[{'name':n,'sex':'Female','included':True} for n in names]}
            rp.write_reference_panel(table,meta,panel)
            with self.assertRaisesRegex(ValueError,'normalization'):
                rp.load_panel_for_calling(panel,bed,'hg19')
            with patch.object(normalize,'gc_curve',side_effect=AssertionError('Panel GC correction')):
                loaded,used_meta=rp.load_panel_for_calling(panel,bed,'hg19',library_only=True,run_samples=['R0'])
            self.assertNotIn('norm:R0',loaded)
            self.assertEqual(used_meta['normalization'],'library_median_v1')
            np.testing.assert_array_equal(loaded['norm:R1'],np.round(frame.R1/frame.R1.median(),6))
            with self.assertRaisesRegex(ValueError,'genome'):
                rp.load_panel_for_calling(panel,bed,'hg38',library_only=True)


if __name__=='__main__':
    unittest.main()

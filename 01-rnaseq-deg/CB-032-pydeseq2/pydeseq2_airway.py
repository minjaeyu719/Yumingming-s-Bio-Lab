# CB-032: pydeseq2로 RNA-seq 차등발현 분석하기 — R 없이 파이썬으로 실행하는 DESeq2 (카운트부터 볼케이노 플롯까지)
# Tutorial: https://yumingming.tistory.com/154
# Blog: Yumingming's Bio Lab (Pipette & Pipeline)

import sys,warnings,time; warnings.filterwarnings('ignore'); sys.stdout.reconfigure(encoding='utf-8')
import pandas as pd,numpy as np
from importlib.metadata import version
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
from pydeseq2.default_inference import DefaultInference
if __name__=='__main__':
    v=version('pydeseq2'); t0=time.time()
    counts=pd.read_csv('airway_counts.csv',index_col=0); meta=pd.read_csv('airway_coldata.csv',index_col=0).loc[counts.index]
    counts=counts.loc[:,counts.sum(axis=0)>=10]; meta['dex']=pd.Categorical(meta['dex'],categories=['untrt','trt'])
    inf=DefaultInference(n_cpus=4)
    dds=DeseqDataSet(counts=counts,metadata=meta,design='~cell + dex',refit_cooks=True,inference=inf); dds.deseq2()
    ds=DeseqStats(dds,contrast=['dex','trt','untrt'],alpha=0.05,inference=inf); ds.summary()
    r=ds.results_df.copy(); r.to_csv('py_%s.csv'%v)
    disp=dds.var['dispersions'] if 'dispersions' in dds.var else dds.varm['dispersions']
    pd.DataFrame({c:np.asarray(dds.var[c]) for c in dds.var.columns if np.asarray(dds.var[c]).ndim==1 and np.asarray(dds.var[c]).dtype!=object},index=dds.var_names).to_csv('py_%s_var.csv'%v)
    p=r.dropna(subset=['padj']); s=p.padj<.05
    print('\n###',v,'padj',len(p),'sig',int(s.sum()),'up',int((s&(p.log2FoldChange>1)).sum()),'down',int((s&(p.log2FoldChange<-1)).sum()),'%.0f초'%(time.time()-t0))

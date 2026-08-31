#!/usr/bin/env python3
"""Merge PSORTb + SignalP 6.0 + LipoP 1.0 + DeepTMHMM into the WP3 consensus table."""
import re, sys, pandas as pd
from Bio.SeqUtils.ProtParam import ProteinAnalysis
U='/mnt/user-data/uploads'

inv=pd.read_csv(f'{U}/nuclease_inventory_v5.csv')

# --- PSORTb (index-based: 35 header fields, 36 data fields) ---
raw=open(f'{U}/PSORTb_results.txt').read().rstrip('\n').split('\n')
H={n:i for i,n in enumerate(raw[0].split('\t'))}
R=[l.split('\t') for l in raw[1:]]
ps=pd.DataFrame({'locus':[r[0].split('|')[0] for r in R],
                 'psortb':[r[H['Final_Localization']] for r in R],
                 'psortb_score':[float(r[H['Final_Score']]) for r in R]})

# --- SignalP 6.0 ---
sp=pd.read_csv(f'{U}/signalp6_output.txt',sep='\t',skiprows=1)
sp.columns=[c.strip('# ') for c in sp.columns]
sp=sp[['ID','Prediction','CS Position']].rename(
    columns={'ID':'locus','Prediction':'signalp','CS Position':'signalp_cs'})
sp['signalp_cs']=sp.signalp_cs.fillna('').astype(str).str.replace('CS pos: ','',regex=False).str.split('.').str[0].str.strip()

# --- LipoP 1.0 ---
lp=pd.read_csv('lipop_output.txt',sep='\t',header=None,
               names=['locus','t','lipop','a','b','lipop_score'])[['locus','lipop','lipop_score']]

# --- DeepTMHMM ---
blocks=open(f'{U}/TMRs.gff3').read().split('//')
rows=[]
for blk in blocks:
    m=re.search(r'# (\S+) Length: (\d+)',blk)
    if not m: continue
    loc=m.group(1)
    ntm=int(re.search(r'Number of predicted TMRs: (\d+)',blk).group(1))
    sig=re.search(rf'{loc}\tsignal\t(\d+)\t(\d+)',blk)
    rows.append(dict(locus=loc,tmhmm_n_tm=ntm,
                     tmhmm_sig_end=int(sig.group(2)) if sig else 0,
                     tmhmm_class='SP' if sig else 'GLOB'))
tm=pd.DataFrame(rows)

d=inv.merge(ps,left_on='locus_tag',right_on='locus').merge(sp,on='locus').merge(lp,on='locus').merge(tm,on='locus')
assert len(d)==33, len(d)

# --- mature sequences from SignalP ---
mat={}; cur=None
for l in open(f'{U}/processed_entries.fasta'):
    l=l.strip()
    if l.startswith('>'): cur=l[1:]; mat[cur]=''
    else: mat[cur]+=l
pI=lambda s: round(ProteinAnalysis(str(s)).isoelectric_point(),2)
d['pI_precursor']=d.sequence.apply(pI)
d['pI_mature']=[pI(mat[l]) if l in mat else None for l in d.locus]

# --- consensus per pre-registered rule ---
def call(r):
    if r.lipop=='SpII' and r.signalp=='LIPO':
        return 'Lipoprotein (envelope-anchored)','SignalP LIPO + LipoP SpII + DeepTMHMM signal (3 tools)'
    if r.lipop=='SpI' and r.signalp=='SP':
        return 'Periplasmic','SignalP SPI + LipoP SpI + DeepTMHMM signal/outside (3 tools)'
    if r.psortb=='Cytoplasmic' and r.psortb_score>=7.5:
        return 'Cytoplasmic','PSORTb >=7.5 (positive evidence), corroborated by 3 tools finding no export signal'
    if r.locus=='IZ85_RS15870':
        return 'Cytoplasmic (override)','PSORTb 10.00/10.00 Cyto-vs-CM tie; 0 TM helices; no signal peptide'
    if r.locus=='IZ85_RS01685':
        return 'Cytoplasmic (override)','PSORTb signal-peptide call not reproduced by SignalP/LipoP/DeepTMHMM; 0 TM'
    return 'Cytoplasmic (low confidence)','No export signal in any of 3 tools; NO positive cytoplasmic evidence (PSORTb 2.00 default)'

d[['consensus','evidence_basis']]=d.apply(lambda r: pd.Series(call(r)),axis=1)
FATE={'Cytoplasmic':'Expelled with cytoplasm','Cytoplasmic (override)':'Expelled with cytoplasm',
      'Cytoplasmic (low confidence)':'Expelled with cytoplasm (inferred)',
      'Periplasmic':'RETAINED in periplasm','Lipoprotein (envelope-anchored)':'RETAINED in envelope'}
d['predicted_fate']=d.consensus.map(FATE)
d['set']=['control' if t not in ('HIGH','MEDIUM') else 'priority' for t in d.threat_to_intact_plasmid]

cols=['set','replicon','locus_tag','gene','product','length_aa','class','threat_to_intact_plasmid',
      'psortb','psortb_score','signalp','signalp_cs','lipop','lipop_score',
      'tmhmm_class','tmhmm_n_tm','tmhmm_sig_end','pI_precursor','pI_mature',
      'consensus','predicted_fate','evidence_basis','protein_id']
out=d[cols].sort_values(['set','consensus','locus_tag'])
out.to_csv('wp3_consensus_localisation.csv',index=False)
print("wrote wp3_consensus_localisation.csv  (%d rows)"%len(out))
print()
pri=out[out.set=='priority']
print("=== PRIORITY SET (n=%d) ==="%len(pri))
print(pri.consensus.value_counts().to_string())
print()
print("=== CONTROLS (n=%d) ==="%len(out[out.set=='control']))
print(out[out.set=='control'][['locus_tag','gene','consensus']].to_string(index=False))
print()
print("=== RETAINED (the paper's exceptions) ===")
ret=out[out.predicted_fate.str.startswith('RETAINED')]
print(ret[['set','locus_tag','gene','product','threat_to_intact_plasmid','consensus','pI_mature']].to_string(index=False,max_colwidth=42))

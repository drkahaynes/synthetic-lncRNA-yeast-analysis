"""Verification of generated outputs against archived analysis tables."""
import csv, math, collections
from pathlib import Path
import openpyxl

import argparse
parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument("archive_dir",type=Path,help="directory containing original archived CSV/XLSX reference tables")
parser.add_argument("screen_results",type=Path,help="results from full-screen pipeline")
parser.add_argument("fig3_results",type=Path,help="results from focused RepA pipeline")
args=parser.parse_args()
base=args.archive_dir; out=args.screen_results; fig3=args.fig3_results
def rows(p):
 with p.open(newline='',encoding='utf-8-sig') as f: return list(csv.DictReader(f))
def key(row,fields): return tuple(str(row[f]) for f in fields)
def index(path,fields): return {key(r,fields):r for r in rows(path)}
def canon(x):
 if x in ("",None): return None
 try: return float(x)
 except (ValueError,TypeError): return str(x)
def compare(label,pairs):
 n=0; delta=0; errors=[]
 for k,x,y in pairs:
  x,y=canon(x),canon(y); n+=1
  if isinstance(x,float) and isinstance(y,float):
   delta=max(delta,abs(x-y))
   if not math.isclose(x,y,abs_tol=1e-8,rel_tol=0): errors.append((k,x,y))
  elif x!=y: errors.append((k,x,y))
 print(label,':',n,'compared;',len(errors),'mismatches; max abs difference',format(delta,'.3g'))
 if errors: print(errors[:10]); raise AssertionError(label)
old=rows(base/'replicate_metrics.csv')
new=index(out/'threshold_crossings.csv',['sample','threshold'])
compare('Replicate crossing times', ((r['sample']+' '+q,r['T'+q],new[r['sample'],q]['crossing_time']) for r in old for q in ['0.2','0.3','0.4','0.5','0.6','0.7','0.8']))
compare('Replicate curve status', ((r['sample'],r['status'],new[r['sample'],'0.4']['curve_status']) for r in old))
a=index(out/'AUC_replicates.csv',['sample'])
compare('Full-screen AUCs',((r['sample'],r['AUC'],a[(r['sample'],)]['AUC']) for r in old))
for file,keys,fields in [('threshold_summary.csv',['architecture','RBP','carbon','threshold'],['recorded','crossed','mean','SD']),('deltaT_summary.csv',['architecture','RBP','threshold'],['Glu_recorded','Gal_recorded','Glu_crossed','Gal_crossed','Glu_mean','Gal_mean','deltaT','status']),('interaction_details.csv',['architecture','RBP'],['observed','RNA_only','fusion_only','baseline','expected','interaction','status'])]:
 n=index(out/file,keys); o=rows(base/file); assert len(n)==len(o)
 compare(file,((key(r,keys)+(f,),r[f],n[key(r,keys)][f]) for r in o for f in fields))
counts=index(out/'interaction_counts.csv',['architecture'])
w=openpyxl.load_workbook(base/'Figure6_I04_counts.xlsx',read_only=True,data_only=True)
compare('Figure 5C counts at ±50',(((r[1],f),r[i],counts[(r[1],)][f]) for r in list(w['Counts 50 min'].values)[1:] for i,f in enumerate(['positive','near_zero','negative','non_evaluable','total'],2)))
se=index(out/'interaction_details.csv',['architecture','RBP'])
compare('Approximate SE across eight means',(((r[0],r[1]),r[3],se[(r[0],r[1])]['approx_SE']) for r in list(w['Interaction estimates'].values)[1:]))
w.close()
for file,sheet,location,cols,field in [('Fig5B_I04_replicates.xlsx','Calculations',out,(0,1,2,10),'I_matched'),('Fig3_I04_replicates.xlsx','Replicate calculations',fig3,(0,1,2,11),'I_matched')]:
 w=openpyxl.load_workbook(base/file,read_only=True,data_only=True)
 n=index(location/'interaction_replicates.csv',['architecture','RBP','replicate'])
 i,j,k,v=cols
 compare(file,(((r[i],r[j],r[k]),r[v],n[(r[i],r[j],str(r[k]).removeprefix('r'))][field]) for r in list(w[sheet].values)[1:]));w.close()
w=openpyxl.load_workbook(base/'FigS3CD_RBP_Sir2_AUC_replicates_delta_double_delta.xlsx',read_only=True,data_only=True)
n=index(out/'AUC_replicates.csv',['architecture','RBP','carbon','replicate'])
compare('S3 raw AUC',(((r[0],r[1],j),r[j+1],n[('none',r[0].removeprefix('KSY1'),r[1],str(j))]['AUC']) for r in list(w['1 Raw AUC'].values)[4:] if r[0] and str(r[0]).startswith('KSY1') for j in (1,2,3)))
n=index(out/'AUC_contrast_replicates.csv',['architecture','RBP','replicate'])
for sheet,field in [('2 Delta AUC','deltaAUC'),('3 Double delta AUC','double_deltaAUC')]:
 compare('S3 '+sheet,(((r[0],j),r[j+1],n[('none',r[0].removeprefix('KSY1'),str(j))][field]) for r in list(w[sheet].values)[4:] if r[0] and str(r[0]).startswith('KSY1') for j in (1,2,3)))
w.close()
af=index(out/'AUC_wide.csv',['architecture','RBP'])
compare('S4 raw AUC',(((r['KSY2'],c,j),r[f'{label} R{j}'],af[(r['KSY2'],'none')][f'{c}_r{j}']) for r in rows(base/'C_AUC_replicates.csv') for c,label in [('Glu','Glucose'),('Gal','Galactose')] for j in (1,2,3)))
compare('S4 double-delta AUC',(((r['KSY2'],j),r[f'Gal Rep {j} ΔΔ'],n[(r['KSY2'],'none',str(j))]['double_deltaAUC']) for r in rows(base/'FigS4_D_double_delta_AUC_replicates.csv') for j in (1,2,3)))
print('Total curve slots:',len(old),collections.Counter(x['status'] for x in old))
print('Categories:', {f:sum(int(x[f]) for x in counts.values()) for f in ['positive','near_zero','negative','non_evaluable']})

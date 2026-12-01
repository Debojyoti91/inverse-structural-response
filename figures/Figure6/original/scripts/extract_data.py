"""Reconstruct plotted data and verify frozen predictions against matched raw rows. No QC imports."""
import csv,json,hashlib
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parents[1]; SD=ROOT/'source_data'; B=SD/'archive/wu_boxer'; SO=B/'second_order'
def read(p): return json.loads(p.read_text())
def csvread(p): return list(csv.DictReader(p.open()))
def write(name,rows):
    with (SD/name).open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def ms(a): return float(np.mean(a)),float(np.std(a,ddof=1)/np.sqrt(len(a)))
f1=read(B/'FROZEN_PREDICTIONS.json'); f2=read(SO/'SECOND_ORDER_FROZEN_PREDICTIONS.json'); v1=read(B/'FINAL_VALIDATION.json'); v2=read(SO/'SECOND_ORDER_VALIDATION.json')
# Validate packaged input hashes before calculating any plotted value.
for r in csvread(SD/'INPUT_MANIFEST_SHA256.csv'):
    assert hashlib.sha256((ROOT/r['packaged_path']).read_bytes()).hexdigest()==r['sha256'],r
# Original endpoint table is independently indexed by the final release audit.
evidence=csvread(SD/'archive/EVIDENCE_INDEX_SHA256.csv')
r=next(r for r in evidence if r['path_relative_to_KSI_ISR_pilot/run_001/restart_hydrogen_01'].endswith('/tables/tv_final_summary.csv'))
assert hashlib.sha256((SD/'archive/ksi/tv_final_summary.csv').read_bytes()).hexdigest()==r['sha256']
fin=csvread(SD/'archive/ksi/tv_final_summary.csv'); tgt={r['label']:r for r in csvread(SD/'archive/ksi/tv_targets_summary.csv')}
C=[]
for r in fin:
    C.append(dict(label=r['label'],variant=r['variant'],target=float(r['target_MVcm']),DFT_field=float(r['actual_delta_field_MVcm']),harmonic_energy=float(r['predicted_energy_kcal_mol']),DFT_energy=float(r['actual_energy_kcal_mol']),field_tolerance=float(r['field_tolerance_MVcm']),energy_tolerance=float(r['energy_tolerance_kcal_mol']),field_pass=r['field_attainment_pass'],energy_pass=r['harmonic_energy_pass'],predicted_field=float(tgt[r['label']]['predicted_delta_field_MVcm']),source='archive/ksi/tv_final_summary.csv; tv_targets_summary.csv'))
assert len(C)==8 and sum(r['field_pass']=='True' and r['energy_pass']=='True' for r in C)==6
write('panel_c_all_eight_endpoints.csv',C);write('panel_b_both_responses.csv',[r for r in C if r['variant']=='probe_frozen'])
pub=[r for r in csvread(B/'PUBLISHED_TABLE_S5.csv') if 'Table S5' in r['location']]
px=np.array([float(r['translation_s_A']) for r in pub]);py=np.array([float(r['F_total_MVcm']) for r in pub]);pq=np.polyfit(px,py,2)
d0=v1['reference']['O16_OL_model_A'];pd0=float(pub[0]['O16_OL_A'])
# Study and endpoints: use common density-40 seeds, preserving orientation pairing.
tags={-.05:'study_sm0_050',-.03:'study_sm0_030',0:'study_sp0_000',.03:'study_sp0_030',.05:'study_sp0_050',.1:'endpoint_sp0_100',.2:'endpoint_sp0_200'}
R={s:read(SO/'raw'/f'{tag}.json') for s,tag in tags.items()}
D={s:{r['seed']:r['Ftot_CO_average'] for r in rec['rows'] if r['density']==40} for s,rec in R.items()}
seeds=sorted(set.intersection(*[set(d) for d in D.values()]));assert len(seeds)==30
A={s:np.array([d[k] for k in seeds]) for s,d in D.items()}
k1=f1['positions']['CO_average']['Ftot']['k']; k=f2['primary']['Ftot']['k'][0];k2=f2['primary']['Ftot']['k2'][0]
KR=(.05**2*(A[.03]-A[-.03])/.06-.03**2*(A[.05]-A[-.05])/.10)/(.05**2-.03**2)
K2=(A[.05]-2*A[0]+A[-.05])/.05**2
assert np.allclose(ms(KR),f2['primary']['Ftot']['k'],atol=1e-9)
assert np.allclose(ms(K2),f2['primary']['Ftot']['k2'],atol=1e-9)
# First-order raw finite difference, five orientations, independently reconstructed.
def raw1(name):
    return {r['seed']:r['Ftot_CO_average'] for r in read(B/'raw'/name)['rows'] if r['density_pts_per_A2']==40}
p,m=raw1('fd_sp0_010.json'),raw1('fd_sm0_010.json'); common=sorted(set(p)&set(m),key=str);k1raw=np.array([(p[s]-m[s])/.02 for s in common]);assert np.allclose(ms(k1raw),(k1,v1['derivative']['k_total_se']))
write('frozen_derivatives.csv',[dict(model='ISR-1',k=k1,k_se=ms(k1raw)[1],k2=0,k2_se='',source='archive/wu_boxer/FROZEN_PREDICTIONS.json'),dict(model='ISR-2',k=k,k_se=ms(KR)[1],k2=k2,k2_se=ms(K2)[1],source='archive/wu_boxer/second_order/SECOND_ORDER_FROZEN_PREDICTIONS.json')])
write('panel_e_curves.csv',[dict(s=float(s),ISR1=k1*s,ISR2=k*s+.5*k2*s*s) for s in np.linspace(0,.2,401)])
cmp=csvread(SO/'LINEAR_VS_SECOND_ORDER_COMPARISON.csv');E=[];F=[];metrics={}
for model,lab in [('ISR-1','first-order frozen linear'),('ISR-2','second order (k_R + k2)')]:
    errors=[]
    for s in (.1,.2):
        ref=next(r for r in cmp if r['component']=='Total' and float(r['s_A'])==s and r['prediction']==lab)
        df,dfse=ms(A[s]-A[0]);pred=k1*s if model=='ISR-1' else k*s+.5*k2*s*s
        err=pred-df
        ese=float(np.hypot(dfse,ms(k1raw)[1]*s)) if model=='ISR-1' else ms(KR*s+.5*K2*s*s-(A[s]-A[0]))[1]
        assert abs(df-float(ref['dF_DFT_endpoint_MVcm']))<1e-10
        assert abs(pred-float(ref['dF_pred_MVcm']))<1e-10
        assert abs(ese-float(ref['err_vs_DFT_se']))<1e-10
        E.append(dict(model=model,s=s,prediction=pred,DFT=df,DFT_se=dfse,published=float(next(r for r in pub if float(r['translation_s_A'])==s)['dF_total_printed_MVcm']),signed_error=err,error_se=ese))
        ae=abs(err);lo=max(0,ae-2*ese);hi=ae+2*ese
        F.append(dict(model=model,s=s,absolute_relative_error_pct=100*ae/abs(df),lower_2SE_transformed_pct=100*lo/abs(df),upper_2SE_transformed_pct=100*hi/abs(df),signed_error=err,error_se=ese,denominator_DFT=df))
        errors.append(err)
    metrics[model]=dict(MAE=float(np.abs(errors).mean()),RMSE=float(np.sqrt(np.mean(np.square(errors)))))
    assert abs(metrics[model]['MAE']-v2['aggregate'][lab+' | Total']['MAE_vs_DFT'])<1e-10
write('panel_e_endpoints.csv',E);write('panel_f_absolute_errors.csv',F)
end=d0+.1;assert pd0<=d0<end<=max(float(r['O16_OL_A']) for r in pub)
intervals=[dict(series='Wu & Boxer (2016)',start=pd0,end=float(pub[1]['O16_OL_A']),dF=float(pub[1]['dF_total_printed_MVcm']),kind='published'),dict(series='Wu & Boxer (2016), interpolated',start=d0,end=end,dF=float(np.polyval(pq,end-pd0)-np.polyval(pq,d0-pd0)),kind='quadratic interpolation within published range'),dict(series='DFT (this work)',start=d0,end=end,dF=ms(A[.1]-A[0])[0],kind='30 matched orientations')]
write('panel_d_distance_intervals.csv',intervals)
write('orientation_resolved_fields.csv',[dict(s=s,seed=seed,F=float(A[s][i]),dF=float(A[s][i]-A[0][i]),source=f'archive/wu_boxer/second_order/raw/{tags[s]}.json') for s in sorted(A) for i,seed in enumerate(seeds)])
summary=dict(k1=k1,k=k,k2=k2,d0=d0,n=30,metrics=metrics,MAE_correct_2dp=f"{metrics['ISR-2']['MAE']:.2f}",intervals=intervals,validation_first_order=v1.get('verdict'),validation_literal=v2['verdict_literal_prespecified_numerical_gate'],validation_amended=v2['verdict_with_amendment3_equivalence_gate'])
(SD/'verified_summary.json').write_text(json.dumps(summary,indent=2));print(json.dumps(summary,indent=2))

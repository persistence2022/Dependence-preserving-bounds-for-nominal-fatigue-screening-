                                                                                     
from make_figures import *

def amplitude_legend(d,p,connect=True):
    for j,label in enumerate(['+100 μrad','−100 μrad']):
        x=p['ox']+38+j*96;y=p['oy']+5
        if connect:line(d,x-6,y,x+6,y,INK,1.10,[4,2] if j else None).__dict__['_publication_role']='legend'
        draw_marker(d,x,y,INK,'circle',1.8,j==1);txt(d,x+10,y-2,label,7.5)

def f10():
    base=ST/'03_local_only/attribution';rr=read(base/'attribution_summary.csv');rat=read(base/'correction_attribution.csv')
    ar=[r for r in rr if r['Mesh']=='A20MATCH' and r['Matrix']=='central_half' and r['Role']=='primary'];ra=sorted([r for r in rat if r['Mesh']=='A20MATCH' and r['Matrix']=='central_half'],key=lambda r:float(r['Amplitude_urad']),reverse=True)
    d=new('Why a smaller residual can give a larger goal error','Observed A20 endpoint pairs; algebraic attribution, checked across four chord choices',rows=3)
    p=panel(d,0,'Magnitude and direction act together',(-.4,3.4),(1e-5,1e5),'B1 / B0 magnitude ratio','Multiplicative factors',xticks=[],yticks=[1e-4,.01,1,100,1e4],ylog=True)
    for j,r in enumerate(ra):
        points(p,np.arange(4)+(j-.5)*.12,[float(r[k]) for k in ['ResidualRatio','AbsCosineRatio','AbsProjectionRatio','AbsObservedRatio']],INK,1.8,False,open=j==1)
    for k,s in enumerate(['Norm','|cos ψ|','|Projection|','|Goal error|']):txt(d,p['px'](k),p['y']-13,s,7,anchor='middle')
    line(d,p['x'],p['py'](1),p['x']+p['w'],p['py'](1),INK,.85,[4,2]);amplitude_legend(d,p,False)
    for ix,amp in [(1,100),(2,-100)]:
        p=panel(d,ix,f'Signed balance at {amp:+d} μrad',(-.5,2.5),(-.2,.2),'P + C + E_def = observed target error','Signed contribution (N mm)',xticks=[],yticks=[-.2,-.1,0,.1,.2])
        for j,mode in enumerate(['B0','B1']):
            r=next(r for r in ar if r['Mode']==mode and abs(float(r['Amplitude_urad'])-amp)<1e-5)
            for k,key in enumerate(['Projection_Nmm','Defect_Nmm','Observed_Nmm']):
                xx=k+(j-.5)*.32;val=float(r[key]);d.add(Rect(p['px'](xx-.13),p['py'](min(0,val)),p['px'](xx+.13)-p['px'](xx-.13),abs(p['py'](val)-p['py'](0)),fillColor=HexColor(C[j]),strokeColor=None))
        for k,s in enumerate(['Projection P','Defect E_def','Observed']):txt(d,p['px'](k),p['y']-13,s,7.3,anchor='middle')
        line(d,p['x'],p['py'](0),p['x']+p['w'],p['py'](0),INK,.85);legend(d,p['ox']+36,p['oy']+3,[('B0',C[0],{'kind':'patch'}),('B1',C[1],{'kind':'patch'})],68)
    p=panel(d,3,'Loss of cancellation',(-.3,1.3),(0,1),'Update state','Cancellation fraction',xticks=[],yticks=[0,.25,.5,.75,1])
    for j,r in enumerate(ra):points(p,[0,1],[float(r['CancellationB0']),float(r['CancellationB1'])],INK,1.8,True,[4,2] if j else None,open=j==1)
    for k,s in enumerate(['B0 frozen','B1 corrected']):txt(d,p['px'](k),p['y']-13,s,8,anchor='middle')
    amplitude_legend(d,p)
    variants=['central_half','positive_half','negative_half','symmetric_central_half'];vr=[r for r in rat if r['Mesh']=='A20MATCH']
    for ix,key,title,ylim,yt in [(4,'AbsDefectRatio','Defect shrinks for every chord',(1e-6,1e-4),[1e-6,1e-5,1e-4]),(5,'AbsProjectionRatio','Projection depends on both factors',(.6,1.7),[.6,1,1.4])]:
        p=panel(d,ix,title,(-.3,3.3),ylim,'Chord construction','B1 / B0 absolute ratio',xticks=[],yticks=yt,ylog=ix==4)
        for j,amp in enumerate([100,-100]):
            vals=[float(next(r[key] for r in vr if r['Matrix']==name and abs(float(r['Amplitude_urad'])-amp)<1e-5)) for name in variants];points(p,range(4),vals,INK,1.8,True,[4,2] if j else None,open=j==1)
        for k,s in enumerate(['Central','Positive','Negative','Symmetric']):txt(d,p['px'](k),p['y']-13,s,7,anchor='middle')
        amplitude_legend(d,p)
    save(d,10,'goal_error_attribution',[base/'attribution_summary.csv',base/'correction_attribution.csv',base/'projection_component_terms.csv',base/'validation.json',ST/'03_local_only/attribution_protocol.json',ST/'03_local_only/run_attribution.py'],
         "Figure S7. Direction and cancellation in the two A20MATCH update reversals. B0/B1 denote frozen/once-corrected responses. (a) B1-to-B0 ratios of residual norm, alignment |cos ψ|, projection magnitude and action-error magnitude. ψ is the angle between residual and goal direction. (b) Signed balance at +100 μrad. (c) Signed balance at −100 μrad. Projection P, coordinate term C and matrix-defect term E_def sum to the observed error, in N mm. |C| < 5 × 10⁻¹² N mm. (d) Cancellation fraction κ, measuring cancellation among those signed terms. Panels (a)–(d) use the central chord. (e) Defect-magnitude ratios and (f) projection-magnitude ratios across four chords. Filled/open markers denote +100/−100 μrad. Equations (S3) and (S14) define the balances.",
         'Residual norm decreases by about four orders of magnitude; direction and lost cancellation explain the signed balance, conditional on the chord. Defect amplification is inconsistent with these two examples.','H2; competing explanations','Main manuscript')
    REG[-1]['Panels']=6

def screening_decision_panels():
    allr=read(RES/'benchmark_cases.csv');rr=[r for r in allr if r['Cohort']=='new_numerical_audit'];d=new('Bounded screening in four prescribed operator families','72 correlated scenarios; separately retained 144-case regression cohort')
    vmax=math.ceil(max(max(float(r['Reference']),float(r['FirstOrderPrediction'])) for r in rr)*2)/2
    p=panel(d,0,'Prediction without a bound can pass wrongly',(0,vmax),(0,vmax),'Direct-reference nominal index','First-order predicted index')
    line(d,p['px'](0),p['py'](0),p['px'](vmax),p['py'](vmax),INK,.6,[4,2])
    for val,col in [(False,C[0]),(True,C[1])]:
        ar=[r for r in rr if (r['PredictionWrongPass']=='True')==val];points(p,[float(r['Reference']) for r in ar],[float(r['FirstOrderPrediction']) for r in ar],col,1.8,marker='diamond' if val else 'circle')
    line(d,p['px'](.8),p['py'](0),p['px'](.8),p['py'](vmax),GRID,.6);line(d,p['px'](0),p['py'](.8),p['px'](vmax),p['py'](.8),GRID,.6)
    txt(d,p['x']+5,p['y']+p['h']-11,'2 false passes at τ = 0.8',8,color=C[1])
    ar=sorted(rr,key=lambda r:(int(r['Family']),float(r['Rho']),float(r['LoadScale'])));hi=math.ceil(max(float(r['Upper'])/float(r['Reference']) for r in ar))
    p=panel(d,1,'Final bounds contain the references',(0,73),(0,hi),'Scenario, grouped by generated family','Bounds / direct reference',xticks=[1,18,36,54,72])
    line(d,p['px'](0),p['py'](1),p['px'](73),p['py'](1),INK,.6,[4,2])
    for i,r in enumerate(ar,1):
        ref=float(r['Reference']);line(d,p['px'](i),p['py'](float(r['Lower'])/ref),p['px'](i),p['py'](float(r['Upper'])/ref),C[(i-1)//18],.80).__dict__['_publication_role']='error_bar'
    p=panel(d,2,'Refinement effort follows operator radius',(-.5,5.5),(0,1),'Relative operator radius ρ','Fraction of 12 scenarios per radius',xticks=[])
    for j,rho in enumerate(sorted(set(float(r['Rho']) for r in rr))):
        ar=[r for r in rr if float(r['Rho'])==rho];bottom=0
        for k in range(5):
            frac=sum(int(r['LastOrder'])==k for r in ar)/len(ar);d.add(Rect(p['px'](j-.27),p['py'](bottom),p['px'](j+.27)-p['px'](j-.27),p['py'](bottom+frac)-p['py'](bottom),fillColor=HexColor(ORDER_COLOURS[k]),strokeColor=white,strokeWidth=.3));bottom+=frac
        assert abs(bottom-1)<1e-12;txt(d,p['px'](j),p['y']-13,f'{rho:g}',7.5,anchor='middle')
    legend(d,p['ox']+30,p['oy']+3,[(f'k={k}',ORDER_COLOURS[k],{'marker':SERIES_MARKER[k],'connect':False}) for k in range(5)],38)
    lim=10**math.ceil(math.log10(max(float(r['InitialWidth']) for r in rr)));low=10**math.floor(math.log10(min(float(r['FinalWidth']) for r in rr)))
    p=panel(d,3,'Refinement contracts the target interval',(low,lim),(low,lim),'Initial interval width','Final interval width',xlog=True,ylog=True,xticks=[.01,.1,1,10] if lim>=10 else [.01,.1,1],yticks=[.01,.1,1,10] if lim>=10 else [.01,.1,1])
    line(d,p['px'](low),p['py'](low),p['px'](lim),p['py'](lim),INK,.6,[4,2])
    for k in range(5):
        ar=[r for r in rr if int(r['LastOrder'])==k];points(p,[float(r['InitialWidth']) for r in ar],[float(r['FinalWidth']) for r in ar],ORDER_COLOURS[k],1.8,marker=SERIES_MARKER[k])
    save(d,5,'controlled_screening',[RES/'benchmark_cases.csv',RES/'benchmark_refinement.csv',RES/'benchmark_summary.csv',ST/'02_protocol/protocol.json'],
         "Figure 7. Bounded screening in four prescribed positive-definite operator families. Six operator radii and three load scales per family give 72 correlated scenarios. (a) First-order predictions versus direct references. Vermillion diamonds mark two false passes at τ = 0.8, and the diagonal marks equality. (b) Final intervals divided by their direct references. Colours distinguish the four families and the dashed line denotes unity. (c) Final Neumann orders k among 12 scenarios per radius ρ. (d) Final versus initial interval widths, with colours and symbols identifying k as in (c). Diagonal points require no refinement. Coverage and error counts use the numerical tolerances in Section 2.7. Table 3 compares this cohort with the 144-scenario regression cohort.",
         'No interval violation or wrong bounded decision in 72 new cases; two false passes without bounds. Original 144 cases retained as used regression, with two false passes.','P1; H3')

def f11():
    rr=read(RES/'core_cost_summary.csv');re=read(RES/'core_cost_repeats.csv');opt=read(RES/'core_optimization_equivalence.csv');d=new('What determines computational cost','Five repeated online evaluations; online evaluation with shared preparation reported separately')
    methods=['direct','prediction','screened'];labs=['Direct','First order','Bounded']
    for idx,cohort,title in [(0,'regression','First cohort: 144 numerical cases'),(1,'new_numerical_audit','Second cohort: 72 numerical cases')]:
        ar=[next(r for r in rr if r['Cohort']==cohort and r['Method']==m) for m in methods];hi=math.ceil(max(float(r['MaxOnline_seconds']) for r in ar)*100)/100*1.2
        p=panel(d,idx,title,(-.5,2.5),(0,hi),'Method','Online time per full cohort (s)',xticks=[])
        bars(p,[float(r['MedianOnline_seconds']) for r in ar],labs)
        for j,r in enumerate(ar):
            lo,up=float(r['MinOnline_seconds']),float(r['MaxOnline_seconds'])
            for x1,y1,x2,y2 in [(p['px'](j),p['py'](lo),p['px'](j),p['py'](up)),(p['px'](j)-1.5,p['py'](up),p['px'](j)+1.5,p['py'](up)),(p['px'](j)-1.5,p['py'](lo),p['px'](j)+1.5,p['py'](lo))]:line(d,x1,y1,x2,y2,INK,.80).__dict__['_publication_role']='error_bar'
        txt(d,p['x']+5,p['y']+p['h']-11,'Bars: median; whiskers: observed range',7)
    p=panel(d,2,'Fatigue evaluation dominates online work',(-.5,2.5),(0,1),'Method, second cohort','Share of measured online time',xticks=[])
    keys=['Kernel_seconds','Linear_seconds','Bound_seconds','Fallback_seconds'];colors=[C[0],C[1],C[2],C[3]]
    for j,m in enumerate(methods):
        ar=[r for r in re if r['Cohort']=='new_numerical_audit' and r['Method']==m];total=sum(float(r['Online_seconds']) for r in ar);bottom=0
        for k,key in enumerate(keys):
            frac=sum(float(r[key]) for r in ar)/total;d.add(Rect(p['px'](j-.26),p['py'](bottom),p['px'](j+.26)-p['px'](j-.26),p['py'](bottom+frac)-p['py'](bottom),fillColor=HexColor(colors[k]),strokeColor=None));bottom+=frac
        assert bottom<1.01
        if bottom<1:d.add(Rect(p['px'](j-.26),p['py'](bottom),p['px'](j+.26)-p['px'](j-.26),p['py'](1)-p['py'](bottom),fillColor=HexColor('#8A949E'),strokeColor=None))
        txt(d,p['px'](j),p['y']-13,labs[j],7.5,anchor='middle')
    legend(d,p['ox']+30,p['oy']+3,[('Kernel',C[0],{'kind':'patch'}),('Linear',C[1],{'kind':'patch'}),('Bound',C[2],{'kind':'patch'}),('Other','#8A949E',{'kind':'patch'})],48)
    opthi=math.ceil(max(float(r['Speedup']) for r in opt)*1.15);p=panel(d,3,'Equivalent kernel and interval calculations',(.5,12.5),(0,opthi),'Kernel / interval comparison configuration','Reference / optimized time ratio',xticks=[1,3,5,7,9,11])
    points(p,range(1,13),[float(r['Speedup']) for r in opt],C[2],1.8,marker='triangle');line(d,p['px'](.5),p['py'](1),p['px'](12.5),p['py'](1),INK,.85,[4,2])
    txt(d,p['ox']+33,p['oy']+3,'Maximum relative discrepancy: 4.37 × 10⁻¹⁶',7.5)
    save(d,11,'cost_and_optimization',[RES/'core_cost_summary.csv',RES/'core_cost_repeats.csv',RES/'core_optimization_equivalence.csv'],
         "Figure 8. Computational cost and numerical equivalence. (a) Online times summed over the 144-scenario cohort. (b) Corresponding times for the 72-scenario cohort. Bars show medians and whiskers the observed ranges across five repetitions. Shared preparation is reported separately, and independent reference checks and file output are excluded. (c) Pooled online-time fractions for the 72-scenario cohort. Fatigue kernel, linear algebra, bound propagation and unassigned overhead. (d) Reference-to-optimized timing ratios for 12 kernel or interval configurations. The dashed line marks equal cost. Maximum relative numerical discrepancy is 4.3724 × 10⁻¹⁶. Cohort timings use the tested 36-degree-of-freedom systems.",
         'Bounds improve decision reliability but do not yield speedup here; the measured bottleneck is spectrum evaluation.','H3; computational audit','Supplementary or main cost evidence')

def f12():
    ss=read(RES/'core_parameter_sensitivity_summary.csv');mm=read(RES/'core_parameter_sensitivity_members.csv');d=new('Sensitivity to the inherited mean-correction scale','Historical 345 MPa scale; parameter perturbations at fixed archived points')
    cases=sorted(set(r['CaseID'] for r in ss));scenarios=['S_corr_x0.8','S_corr_x1.0','S_corr_x1.2','S_corr_x1.5','range_only_same_archived_point'];labels=['0.8','1.0','1.2','1.5','Off']
    p=panel(d,0,'Maximum over fixed archived critical points',(-.3,4.3),(.94,1.03),'Correction scale / 345 MPa (or off)','Index / inherited-parameter index',xticks=[],yticks=[.94,.97,1,1.03])
    for k,case in enumerate(cases):
        base=float(next(r['SignedMaxAtArchivedPoints'] for r in ss if r['CaseID']==case and r['Scenario']=='S_corr_x1.0'));points(p,range(5),[float(next(r['SignedMaxAtArchivedPoints'] for r in ss if r['CaseID']==case and r['Scenario']==s))/base for s in scenarios],C[k],1.8,True,SERIES_DASH[k],marker=SERIES_MARKER[k])
    for k,lab in enumerate(labels):txt(d,p['px'](k),p['y']-13,lab,7.5,anchor='middle')
    legend(d,p['ox']+24,p['oy']+3,[(names[c],C[k],{'dash':SERIES_DASH[k],'marker':SERIES_MARKER[k]}) for k,c in enumerate(cases)],49)
    p=panel(d,1,'Largest pointwise parameter effect',(.99,1.15),(0,1),'Index ratio at S_corr = 276 MPa','Empirical fraction of archive rows',xticks=[1,1.05,1.1,1.15],yticks=[0,.25,.5,.75,1])
    for k,case in enumerate(cases):
        vals=np.sort([float(r['SignedRatioToNominal']) for r in mm if r['CaseID']==case and r['Scenario']=='S_corr_x0.8']);points(p,vals,np.arange(1,len(vals)+1)/len(vals),C[k],1.8,True,SERIES_DASH[k],marker=SERIES_MARKER[k],every=38)
    p=panel(d,2,'Positive-envelope counterexamples persist',(-.3,4.3),(0,250),'Correction scale / 345 MPa (or off)','Rows with positive envelope < signed',xticks=[],yticks=[0,50,100,150,200,250])
    vals=[sum(int(r['PositiveEnvelopeBelowSigned']) for r in ss if r['Scenario']==s) for s in scenarios];bars(p,vals,labels,[C[1]]*4+[C[2]])
    for k,v in enumerate(vals):txt(d,p['px'](k),p['py'](v)+4,str(v),8,anchor='middle')
    p=panel(d,3,'Bound tightness under parameter scenarios',(-.3,4.3),(0,1.3),'Correction scale / 345 MPa (or off)','Maximum-index upper excess (%)',xticks=[],yticks=[0,.4,.8,1.2])
    for k,case in enumerate(cases):
        vals=[]
        for s in scenarios:
            r=next(r for r in ss if r['CaseID']==case and r['Scenario']==s);vals.append(100*(float(r['UpperMax'])/float(r['SignedMaxAtArchivedPoints'])-1))
        points(p,range(5),vals,C[k],1.8,True,SERIES_DASH[k],marker=SERIES_MARKER[k])
    for k,lab in enumerate(labels):txt(d,p['px'](k),p['y']-13,lab,7.5,anchor='middle')
    save(d,12,'correction_scale_sensitivity',[RES/'core_parameter_sensitivity_summary.csv',RES/'core_parameter_sensitivity_members.csv'],
         "Figure S5. Correction-scale sensitivity at retained archived points. (a) Maximum index over each release model’s retained points, normalized by its 345 MPa value. (b) Empirical distributions of memberwise index ratios at 276 MPa. (c) Counts of rows where the positive-envelope index is below the signed index. (d) Percentage excess of the maximum shared-sign upper index over the maximum signed index. Scales are 276, 345, 414 and 517.5 MPa. “Off” removes mean correction. Each scenario retains the same 228 members, endpoints, circumferential positions and M_y directions under four release assumptions. Colours in (a), (b) and (d) identify those assumptions. Empirical fractions describe the finite archive. Normative alternatives appear in Fig. S6.",
         'Mathematical sign-complete coverage persists while numerical values depend on the inherited correction scale; pointwise effects can exceed effects on the maximum.','P1; parameter-source audit','Supplementary')

def f13():
    base=ST/'01_scientific_audit';rr=read(base/'elasticity_decomposition.csv');d=new('Separate S–N branch weighting from mean-stress amplification','Fixed archived point on legacy member 148; analytical sensitivities and central-difference comparisons')
    original=[r for r in rr if r['Variant']=='original']
    p=panel(d,0,'Coefficient elasticity and its S–N base',(.25,1.5),(3,5.2),'Coefficient magnitude / archived magnitude','Logarithmic damage elasticity',xticks=[.25,.5,.75,1,1.25,1.5],yticks=[3,3.5,4,4.5,5])
    for ch,col in [('My',C[0]),('Mz',C[1])]:
        ar=[r for r in original if r['Channel']==ch]
        for key,dash in [('ElasticityA',None),('SNElasticity',[4,2])]:points(p,[float(r['CoefficientFactor']) for r in ar],[float(r[key]) for r in ar],col,0,True,dash)
    legend(d,p['ox']+30,p['oy']+3,[('My',C[0]),('Mz',C[1])],64);txt(d,p['ox']+165,p['oy']+3,'Dashed S–N base',7.2)
    ymax=math.ceil(max(float(r['MeanAmplification']) for r in original)*100)/100
    p=panel(d,1,'Mean correction adds a smaller increment',(.25,1.5),(0,ymax),'Coefficient magnitude / archived magnitude','Mean-correction elasticity',xticks=[.25,.5,.75,1,1.25,1.5])
    for ch,col in [('My',C[0]),('Mz',C[1])]:
        ar=[r for r in original if r['Channel']==ch];points(p,[float(r['CoefficientFactor']) for r in ar],[float(r['MeanAmplification']) for r in ar],col,0,True,None if ch=='My' else [4,2])
    txt(d,p['x']+5,p['y']+p['h']-12,'Zero-mean control: increment = 0',7.5)
    p=panel(d,2,'Branch migration changes the base elasticity',(.25,1.5),(0,1),'Coefficient magnitude / archived magnitude','Damage fraction above the S–N knee',xticks=[.25,.5,.75,1,1.25,1.5],yticks=[0,.25,.5,.75,1])
    for variant,dash in [('original',None),('zero_mean',[4,1.5,1,1.5])]:
        ar=[r for r in rr if r['Channel']=='Mz' and r['Variant']==variant];points(p,[float(r['CoefficientFactor']) for r in ar],[float(r['AboveKneeDamageFraction']) for r in ar],C[0] if variant=='original' else C[2],0,True,dash)
    legend(d,p['ox']+30,p['oy']+3,[('Original',C[0]),('Zero mean',C[2],{'dash':[4,1.5,1,1.5]})],96)
    p=panel(d,3,'Analytic sensitivities match finite differences',(.25,1.5),(0,1.5),'Coefficient magnitude / archived magnitude','Absolute discrepancy (×10⁻⁹)',xticks=[.25,.5,.75,1,1.25,1.5],yticks=[0,.5,1,1.5])
    for key,col in [('DerivativeAbsoluteErrorA',C[0]),('DerivativeAbsoluteErrorS',C[1])]:
        vals=[];xx=sorted(set(float(r['CoefficientFactor']) for r in rr))
        for x in xx:vals.append(1e9*max(float(r[key]) for r in rr if float(r['CoefficientFactor'])==x))
        points(p,xx,vals,col,1.8,marker='circle' if key=='DerivativeAbsoluteErrorA' else 'square')
    legend(d,p['ox']+30,p['oy']+3,[('Coefficient',C[0],{'marker':'circle','connect':False}),('Correction scale',C[1],{'marker':'square','connect':False})],97)
    paths=[base/'elasticity_decomposition.csv',base/'elasticity_baseline.csv']+list(base.glob('*elasticity*.py'))+list(base.glob('*elasticity*.json'))
    save(d,13,'elasticity_mechanism',paths,
         "Figure 4. Damage-elasticity decomposition at the selected point of legacy member 148. (a) Coefficient elasticity E_a (solid) and damage-weighted S–N exponent E_SN (dashed) for the M_y and M_z channels. (b) Mean-correction contribution E_mean = E_a - E_SN = -∂ln D/∂ln S_corr. It vanishes when the means are zero. (c) M_z damage fraction above the knee, f_above, for original and zero means, with E_SN = 5 - 2f_above. (d) Absolute analytical–central-difference discrepancies, maximized over channels and mean variants at each coefficient multiplier. Derivatives use positive damage, admissible correction denominators and steps avoiding S–N branch crossings.",
         'The competing explanation of dominant mean-stress amplification is not supported at this fixed critical point; S–N branch weighting dominates.','P1; functional mechanism','Main manuscript')

def main_review():
    REG.clear()
    for fn in [f2,f3,f4,screening_decision_panels,f6,f7,f8,f10,f11,f12,f13]:fn()
    with (FIG/'figure_registry_quantitative.csv').open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(REG[0]));w.writeheader();w.writerows(REG)
    print(json.dumps({'quantitative_figures_in_this_program':len(REG),'panels':sum(r['Panels'] for r in REG)},indent=2))

if __name__=='__main__':main_review()

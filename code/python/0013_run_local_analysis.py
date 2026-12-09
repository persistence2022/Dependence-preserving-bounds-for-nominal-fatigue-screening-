from __future__ import annotations
import argparse
import csv
import datetime as dt
import hashlib
import json
import platform
import time
from pathlib import Path
import numpy as np

def read(path):
    return json.loads(Path(path).read_text(encoding="utf-8-sig"))

def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()

def write_csv(path, rows):
    with Path(path).open("w", newline="", encoding="utf-8-sig") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

def percent(numerator, denominator):
    return float(100 * abs(numerator) / abs(denominator)) if denominator != 0 else float("nan")

def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stage-root", type=Path, default=Path(__file__).resolve().parents[1])
    parser.add_argument("--force", action="store_true")
    args = parser.parse_args(argv)
    started = time.perf_counter()
    stage = args.stage_root.resolve()
    module = stage / "03_local_only"
    out = module / "results"
    out.mkdir(parents=True, exist_ok=True)
    protocol_path = module / "protocol.json"
    cfg = read(protocol_path)
    if cfg['BaseLength_mm'] != 200:
        raise ValueError('Archived q/p definitions use 200 mm; use ScaleLengths_mm for coordinate-sensitivity analysis')
    root = stage.parent / cfg["SourceRootRelativeToProject"]
    input_path = root / cfg["InputRelativeToSourceRoot"]
    source_manifest_path = input_path.parent / "source_manifest.json"
    x, mf = read(input_path), read(source_manifest_path)
    assert sha(input_path) == mf["InputSHA256"], "Prepared input checksum differs"
    assert sha(root / x["PlanPath"]) == x["PlanSHA256"] == mf["PlanSHA256"]
    bound = {input_path, source_manifest_path, root / x["PlanPath"]}
    for entry in mf["Files"]:
        path = root / entry["Path"]
        assert sha(path) == entry["SHA256"], f"Source checksum differs: {path}"
        bound.add(path)
    bindings = [{"Path": p.relative_to(stage.parent).as_posix(), "SHA256": sha(p)} for p in sorted(bound)]
    version = {"ProtocolSHA256": sha(protocol_path), "PythonSHA256": sha(__file__), "SourceBindings": bindings,
               "Runtime": {"Python": platform.python_version(), "NumPy": np.__version__, "Platform": platform.platform()},
               "Mode": "archived_local_reanalysis", "OutputStageRoot": str(stage)}
    cache_key = hashlib.sha256(json.dumps(version, sort_keys=True).encode()).hexdigest()
    summary_path = out / "summary.json"
    if summary_path.exists() and not args.force:
        old = read(summary_path)
        if old.get("CacheKey") == cache_key and all((out / p).exists() and sha(out / p) == h for p, h in old.get("OutputSHA256", {}).items()):
            print(json.dumps({"CacheHit": True, "CacheKey": cache_key, "Summary": str(summary_path)}, ensure_ascii=False))
            return old
    checks = []

    def check(label, got, wanted, atol=None, rtol=None):
        atol = cfg['ImplementationAbsoluteTolerance_Nmm'] if atol is None else atol
        rtol = cfg['ImplementationRelativeTolerance'] if rtol is None else rtol
        got, wanted = np.asarray(got, float), np.asarray(wanted, float)
        error = float(np.max(np.abs(got - wanted)))
        ok = bool(np.all(np.abs(got - wanted) <= atol + rtol * np.abs(wanted)))
        checks.append({"ID": label, "Passed": ok, "MaximumAbsoluteError": error})
        if not ok:
            raise AssertionError(f"{label}: {error}")

    ep = {}
    for entry in x["Endpoints"]:
        ev = read(root / entry["EvidencePath"])
        rec = read(root / entry["RecordPath"])
        assert ev["ExtractionComplete"] and rec["NativeCompleted"]
        probe = ev["Steps"]["PROBE"]
        port = probe["Port"]
        q = np.asarray(probe["CoordinateState"]["q_dimensionless"])
        p = np.r_[200 * np.asarray(port["RF"]), port["RM"]]
        check(entry["CaseID"] + ":q", q, entry["q"], 0, 0)
        check(entry["CaseID"] + ":p", p, entry["p_Nmm"], 0, 0)
        applied = np.r_[200 * np.asarray(port["AppliedSpatialForce_N"]), port["AppliedSpatialMoment_Nmm"]]
        reaction = np.r_[200 * np.asarray(port["ConstraintRF"]), port["ConstraintRM"]]
        check(entry["CaseID"] + ":applied_plus_reaction", applied + reaction, p)
        p0 = np.r_[200 * np.asarray(entry["ReferencePort"]["RF"]), entry["ReferencePort"]["RM"]]
        ep[entry["CaseID"]] = dict(q=q, p=p, p0=p0, parent=entry["ReferenceEvidenceSHA256"])

    matrices = {}
    for family in ("A24", "A20MATCH"):
        central, pos, neg = np.zeros((6, 6)), np.zeros((6, 6)), np.zeros((6, 6))
        for j in range(6):
            vp = ep[f"CTJ_{family}_C{j+1}_p050"]
            vm = ep[f"CTJ_{family}_C{j+1}_m050"]
            central[:, j] = (vp["p"] - vm["p"]) / (vp["q"][j] - vm["q"][j])
            pos[:, j] = (vp["p"] - vp["p0"]) / vp["q"][j]
            neg[:, j] = (vm["p"] - vm["p0"]) / vm["q"][j]
        matrices[family, "central_half"] = central
        matrices[family, "positive_half"] = pos
        matrices[family, "negative_half"] = neg
        matrices[family, "symmetric_central_half"] = (central + central.T) / 2
        if family == "A24":
            full = np.zeros((6, 6))
            for j in range(6):
                vp, vm = ep[f"CTJ_{family}_C{j+1}_p100"], ep[f"CTJ_{family}_C{j+1}_m100"]
                full[:, j] = (vp["p"] - vm["p"]) / (vp["q"][j] - vm["q"][j])
            matrices[family, "central_full"] = full
    for entry in x["Matrices"]:
        check(entry["Family"] + ":" + entry["Name"], matrices[entry["Family"], entry["Name"]], entry["K"], 1e-6, 1e-13)

    a, b = 4, np.array([0, 1, 2, 3, 5])
    cases, components, decomposition, scales, matrix_rows, synthetic = [], [], [], [], [], []
    for (family, name), k in matrices.items():
        h, kab, kba = k[np.ix_(b, b)], k[a, b], k[b, a]
        z = np.linalg.solve(h.T, kab)
        ks = k[a, a] - kab @ np.linalg.solve(h, kba)
        k0 = matrices[family, "central_half"]
        matrix_rows.append(dict(Mesh=family, Matrix=name, Schur_Nmm=float(ks), Clamped_Nmm=float(k[a, a]),
            SchurToClamped=float(ks / k[a, a]), ComplementCondition2=float(np.linalg.cond(h)),
            NonreciprocityFrobenius=float(np.linalg.norm(k-k.T)/np.linalg.norm(k)),
            RelativeToCentralFrobenius=float(np.linalg.norm(k-k0)/np.linalg.norm(k0)), AdjointNorm=float(np.linalg.norm(z))))

    for pair in x["Pairs"]:
        cid, family = pair["CaseID"], pair["Family"]
        v, w = ep[cid], ep[pair["MixedID"]]
        assert v["parent"] == w["parent"]
        check(cid + ":reference_action", v["p0"], w["p0"], 0, 0)
        e, d = v["q"] - w["q"], v["p"] - w["p"]
        alpha = w["q"][a]
        k0 = matrices[family, "central_half"]
        h0 = k0[np.ix_(b, b)]
        ks0 = k0[a, a] - k0[a, b] @ np.linalg.solve(h0, k0[b, a])
        denominator = abs(ks0 * alpha)
        weak_increment = w["p"][a] - w["p0"][a]
        common = dict(CaseID=cid, MixedID=pair["MixedID"], Mesh=family, Mode=pair["Mode"], Role=pair["Role"], Amplitude_urad=float(alpha*1e6), ParentGroupID=family+"_LOCK2_"+v["parent"][:12], ReferenceParentSHA256=v["parent"])
        dp_dim = d / np.r_[np.repeat(200., 3), np.ones(3)]
        w_dim = w["p"] / np.r_[np.repeat(200., 3), np.ones(3)]
        row = dict(**common, WeakError_Nmm=float(d[a]), WeakErrorPercent=percent(d[a], weak_increment),
                   MixedWeakIncrement_Nmm=float(weak_increment), SchurActionMagnitude_Nmm=float(denominator),
                   ComplementResidual_Nmm=float(np.linalg.norm(d[b])), ResidualPercentOfKsAlpha=percent(np.linalg.norm(d[b]), denominator),
                   ForceErrorNorm_N=float(np.linalg.norm(dp_dim[:3])), MomentErrorNorm_Nmm=float(np.linalg.norm(dp_dim[3:])),
                   ForceErrorPercentOfMixedForceNorm=percent(np.linalg.norm(dp_dim[:3]), np.linalg.norm(w_dim[:3])),
                   FxErrorPercentOfMixed=percent(dp_dim[0], w_dim[0]), ControlMismatch_rad=float(e[a]))
        cases.append(row)
        for j, label in enumerate(("Fx", "Fy", "Fz", "Mx", "My", "Mz")):
            factor = 200. if j < 3 else 1.
            components.append(dict(**common, Component=label, ComponentIndex=j+1, Unit="N" if j<3 else "N mm",
                Candidate=float(v["p"][j]/factor), Mixed=float(w["p"][j]/factor), SignedError=float(d[j]/factor),
                AbsoluteError=float(abs(d[j]/factor)), RelativeToMixedPercent=percent(d[j], w["p"][j])))
        for (mfam, name), k in matrices.items():
            if mfam != family:
                continue
            h, kab, kba = k[np.ix_(b,b)], k[a,b], k[b,a]
            z = np.linalg.solve(h.T, kab)
            ks = k[a,a] - kab @ np.linalg.solve(h,kba)
            eta = d-k@e
            projection = z@d[b]
            control = ks*e[a]
            defect_direct, defect_projected = eta[a], -z@eta[b]
            closure = d[a]-(projection+control+defect_direct+defect_projected)
            check(cid+":"+name+":identity", d[a], projection+control+defect_direct+defect_projected)
            decomposition.append(dict(**common, Matrix=name, ObservedWeakError_Nmm=float(d[a]),
                ProjectedResidual_Nmm=float(projection), ControlMismatch_Nmm=float(control), DefectDirect_Nmm=float(defect_direct),
                DefectProjected_Nmm=float(defect_projected), DefectTotal_Nmm=float(defect_direct+defect_projected),
                Closure_Nmm=float(closure), ProjectionDiscrepancyPercent=percent(projection+control-d[a],d[a]),
                ProjectionCosine=float(projection/(np.linalg.norm(z)*np.linalg.norm(d[b]))) if np.linalg.norm(d[b])>0 else float("nan"),
                EtaNorm_Nmm=float(np.linalg.norm(eta)), StateErrorNorm=float(np.linalg.norm(e[b])), Schur_Nmm=float(ks)))
            if name != "central_half":
                continue
            for length in cfg["ScaleLengths_mm"]:
                t = np.diag([200/length]*3+[1]*3)
                ti = np.diag([length/200]*3+[1]*3)
                kl, dl = ti.T@k@ti, ti.T@d
                hl = kl[np.ix_(b,b)]
                zl = np.linalg.solve(hl.T, kl[a,b])
                projected_l = zl@dl[b]
                tb = t[np.ix_(b,b)]
                covariant = np.sqrt(dl[b]@tb@tb.T@dl[b])
                check(cid+f":scale{length}:projection",projected_l,projection)
                check(cid+f":scale{length}:covariant",covariant,np.linalg.norm(d[b]))
                scales.append(dict(**common, ScaleLength_mm=length, EuclideanResidual_Nmm=float(np.linalg.norm(dl[b])),
                    ResidualPercentOfKsAlpha=percent(np.linalg.norm(dl[b]),denominator), CovariantResidual_Nmm=float(covariant),
                    CovariantResidualPercentOfKsAlpha=percent(covariant,denominator), ProjectedResidual_Nmm=float(projected_l),
                    ProjectionDrift_Nmm=float(projected_l-projection), ComplementCondition2=float(np.linalg.cond(hl))))

    for family in ("A24", "A20MATCH"):
        k = matrices[family,"central_half"]
        h, kab = k[np.ix_(b,b)], k[a,b]
        z = np.linalg.solve(h.T,kab)
        u = z/np.linalg.norm(z)
        basis = np.eye(5)[np.argmin(np.abs(u))]
        v = basis-u*(u@basis)
        v /= np.linalg.norm(v)
        radius = cfg["SyntheticResidualNorm_Nmm"]
        for angle in cfg["SyntheticAngles_deg"]:
            theta = np.deg2rad(angle)
            residual = radius*(np.cos(theta)*u+np.sin(theta)*v)
            state = np.linalg.solve(h,residual)
            actual = kab@state
            expected = radius*np.linalg.norm(z)*np.cos(theta)
            check(f"synthetic:{family}:{angle}:norm", np.linalg.norm(residual),radius)
            check(f"synthetic:{family}:{angle}:target",actual,expected)
            synthetic.append(dict(Mesh=family, Synthetic=True, Meaning="fixed_chord_linear_construction_not_FE",
                Angle_deg=angle, ResidualNorm_Nmm=float(np.linalg.norm(residual)), ProjectionCosine=float(np.cos(theta)),
                TargetError_Nmm=float(actual), ExpectedTargetError_Nmm=float(expected), StateErrorNorm=float(np.linalg.norm(state)),
                DeltaFx_N=float(residual[0]/200),DeltaFy_N=float(residual[1]/200),DeltaFz_N=float(residual[2]/200),
                DeltaMx_Nmm=float(residual[3]),DeltaMz_Nmm=float(residual[4])))

    improvement=[]
    for family in ("A24","A20MATCH"):
        b0={round(r["Amplitude_urad"],6):r for r in cases if r["Mesh"]==family and r["Mode"]=="B0" and r["Role"]=="primary"}
        b1={round(r["Amplitude_urad"],6):r for r in cases if r["Mesh"]==family and r["Mode"]=="B1" and r["Role"]=="primary"}
        for amplitude,r0 in b0.items():
            r1=b1[amplitude]
            improvement.append(dict(Mesh=family,Amplitude_urad=amplitude,B0WeakError_Nmm=r0["WeakError_Nmm"],B1WeakError_Nmm=r1["WeakError_Nmm"],
                B0ResidualPercent=r0["ResidualPercentOfKsAlpha"],B1ResidualPercent=r1["ResidualPercentOfKsAlpha"],
                WeakAbsoluteErrorRatioB1ToB0=abs(r1["WeakError_Nmm"])/abs(r0["WeakError_Nmm"]),
                ResidualRatioB1ToB0=r1["ComplementResidual_Nmm"]/r0["ComplementResidual_Nmm"],
                WeakOutputImproved=abs(r1["WeakError_Nmm"])<=abs(r0["WeakError_Nmm"])))

    outputs={"local_case_metrics.csv":cases,"local_component_errors.csv":components,"local_projection_decomposition.csv":decomposition,
        "normalization_sensitivity.csv":scales,"matrix_diagnostics.csv":matrix_rows,"synthetic_alignment.csv":synthetic,
        "b0_b1_comparison.csv":improvement}
    for name,rows in outputs.items():
        write_csv(out/name,rows)
    (out/"input_version_bindings.json").write_text(json.dumps(version,indent=2),encoding="utf8")
    (out/"verification_checks.json").write_text(json.dumps(checks,indent=2),encoding="utf8")
    output_names=list(outputs)+["input_version_bindings.json","verification_checks.json"]
    primary=[r for r in cases if r["Role"]=="primary"]
    summary=dict(Version=cfg["Version"],ExecutedUTC=dt.datetime.now(dt.timezone.utc).isoformat(),CacheKey=cache_key,
        PythonVersion=platform.python_version(),NumPyVersion=np.__version__,MATLABExecution=False,NewFESolves=0,
        EndpointCount=len(ep),PrimaryPairs=len(primary),ControlPairs=len(cases)-len(primary),IndependentPhysicalSpecimens=0,
        SourceHashesChecked=len(bindings),Checks=len(checks),AllChecksPassed=all(r["Passed"] for r in checks),
        MaximumIdentityClosure_Nmm=max(abs(r["Closure_Nmm"]) for r in decomposition),
        MaximumScaleProjectionDrift_Nmm=max(abs(r["ProjectionDrift_Nmm"]) for r in scales),
        B1WeakOutputWorsening=[r for r in improvement if not r["WeakOutputImproved"]],
        MaximumPrimaryResidualPercent=max(r["ResidualPercentOfKsAlpha"] for r in primary),
        MaximumPrimaryFxErrorPercentOfMixed=max(r["FxErrorPercentOfMixed"] for r in primary),
        ElapsedSeconds=time.perf_counter()-started,OutputSHA256={n:sha(out/n) for n in output_names},
        Interpretation="Archived-point reanalysis using an exact algebraic identity. A20MATCH changes both the mesh and assembly preload. Local residuals quantify action discrepancies.")
    summary_path.write_text(json.dumps(summary,indent=2),encoding="utf8")
    print(json.dumps(summary,indent=2))
    return summary

if __name__=="__main__":
    main()

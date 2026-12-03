from pathlib import Path
from datetime import datetime, timezone
import importlib.metadata
import json
import platform
import subprocess
import os
import traceback
import pandas as pd
from .core import Context, require, sha256, table
from . import analysis, plots
from .. import __version__


def resolve_fit(ctx, cfg, out, task="fit"):
    cfg = dict(cfg, task=task, out=str(out))
    for key in ["counts", "samples", "spikein", "fields"]:
        if key in cfg:
            cfg[key] = str(ctx.path(cfg[key]))
    if cfg.get("rsem_files"):
        cfg["rsem_files"] = {k: str(ctx.path(v)) for k, v in cfg["rsem_files"].items()}
    return cfg


def run_r(ctx, cfg, name, task="fit"):
    out = ctx.out/"models"/name
    out.mkdir(parents=True)
    resolved = resolve_fit(ctx, cfg, out, task)
    path = out/"resolved_model.json"
    path.write_text(json.dumps(resolved, indent=2), encoding="utf-8")
    command = [ctx.config.get("rscript", "Rscript"), "--vanilla", str(Path(__file__).with_name("models.R")), str(path)]
    with (out/"execution.log").open("w", encoding="utf-8") as log:
        env = os.environ.copy()
        if os.name == "nt":
            env["LC_ALL"] = "English_United States.utf8"
        p = subprocess.run(command, stdout=log, stderr=subprocess.STDOUT, text=True, env=env)
    require(p.returncode == 0, f"R {name} failed; inspect {out/'execution.log'}")
    return out


def run(config_path, out):
    ctx = Context(config_path, out)
    require(not ctx.out.exists() or not any(ctx.out.iterdir()), "Output must be empty; preserve earlier versions")
    ctx.out.mkdir(parents=True, exist_ok=True)
    cfg = ctx.config
    require(cfg.get("schema_version") == 1, "Unsupported study configuration version")
    require(cfg.get("analysis_id"), "analysis_id is required")
    require(cfg.get("assembly") == "GRCh38", "Study consensus must use GRCh38")
    started = datetime.now(timezone.utc).isoformat()
    manifest = {"analysis_id":cfg["analysis_id"], "started_utc":started, "status":"running",
                "config_sha256":sha256(ctx.config_path), "python":platform.python_version(),
                "workflow_version":__version__,
                "analysis_source_sha256":{p.name:sha256(p) for p in Path(__file__).parent.iterdir() if p.suffix in ['.py','.R']},
                "software":{p:importlib.metadata.version(p) for p in ["numpy","pandas","scipy","matplotlib"]}}
    (ctx.out/"config_snapshot.json").write_text(json.dumps(cfg, indent=2), encoding="utf-8")
    ct = en = dev = None
    rn = {}
    try:
        if cfg.get("variants"):
            plots.annotation_plot(ctx, analysis.variant_selection(ctx,cfg["variants"]))
            ctx.status.append({"module":"variants","status":"completed_frozen_table"})
        if cfg.get("structure"):
            from .structure import run_structure
            run_structure(ctx,cfg["structure"])
            ctx.status.append({"module":"structure","status":"completed_CA_geometry_only"})
        if cfg.get("cuttag"):
            c = dict(cfg["cuttag"])
            if c.get("fit"):
                model = run_r(ctx,c["fit"],"cuttag")
                c["contrasts"] = {x["name"]:str(model/(x["name"]+".tsv")) for x in c["fit"]["contrasts"]}
                c["id_column"] = "id"
            ct = analysis.cuttag(ctx,c)
            plots.cuttag_plots(ctx,ct)
            ctx.status.append({"module":"cuttag","status":"completed", "input_level":"count_model" if c.get("fit") else "archived_differential_tables"})
        if cfg.get("enhancer"):
            en = analysis.enhancer(ctx,cfg["enhancer"],ct); plots.enhancer_plots(ctx,en)
            ctx.status.append({"module":"enhancer","status":"completed"})
        for label, original in cfg.get("rnaseq",{}).items():
            c = dict(original)
            if c.get("fit"):
                model = run_r(ctx,c["fit"],label)
                c["contrasts"] = {x["name"]:str(model/(x["name"]+".tsv")) for x in c["fit"]["contrasts"]}
                c["id_column"] = "id"
            rn[label] = analysis.rna(ctx,c,label); plots.rna_plots(ctx,rn[label],label)
            if en:
                analysis.compare_burdens(ctx,en,rn[label],label,permutations=cfg.get("permutations",99999))
                plots.burden_comparison_plots(ctx,en,rn[label],label)
            if c.get("ora"):
                analysis.ora(ctx,c["ora"],rn[label],label)
                plots.ora_plot(ctx,label)
            ctx.status.append({"module":label,"status":"completed","model_id":c["model_id"],
                               "input_level":"count_model" if c.get("fit") else "archived_differential_tables"})
        if cfg.get("epimap"):
            linked=analysis.epimap(ctx,cfg["epimap"],ct,en,rn.get(cfg["epimap"].get("rna_module","D0")))
            plots.epimap_plots(ctx,linked)
            ctx.status.append({"module":"epimap","status":"completed"})
        if cfg.get("developmental"):
            dev = analysis.developmental(ctx,cfg["developmental"],ct); plots.developmental_plots(ctx,dev)
            ctx.status.append({"module":"developmental","status":"completed",
                               "input_level":"per_region_or_BED_as_configured"})
        if cfg.get("immunofluorescence"):
            run_r(ctx,cfg["immunofluorescence"],"immunofluorescence","immunofluorescence")
            ctx.status.append({"module":"immunofluorescence","status":"completed_experiment_means"})
        require(len(ctx.status)>0, "No analyses enabled")
        for check in cfg.get("checks",[]):
            actual = table(ctx.out/"tables"/check["output"])
            expected = table(ctx.path(check["expected"]))
            keys, columns = check["keys"], check["columns"]
            require(not actual.duplicated(keys).any() and not expected.duplicated(keys).any(),"Duplicate regression keys")
            joined = actual.merge(expected,on=keys,suffixes=("_actual","_expected"),how="outer",indicator=True)
            require((joined._merge=="both").all(),"Regression table coverage differs")
            import numpy as np
            for c in columns:
                require(np.allclose(joined[c+"_actual"],joined[c+"_expected"],rtol=0,atol=check.get("tolerance",1e-10),equal_nan=True),f"Regression mismatch: {c}")
        manifest["status"] = "completed"
    except Exception as exc:
        manifest["status"] = "failed"
        manifest["error"] = str(exc)
        (ctx.out/"error.txt").write_text(traceback.format_exc(),encoding="utf-8")
        raise
    finally:
        manifest["modules"] = ctx.status
        manifest["inputs_sha256"] = ctx.inputs
        manifest["completed_utc"] = datetime.now(timezone.utc).isoformat()
        manifest["outputs_sha256"] = {str(p.relative_to(ctx.out)):sha256(p) for p in ctx.out.rglob("*") if p.is_file() and p.name!="provenance.json"}
        (ctx.out/"provenance.json").write_text(json.dumps(manifest,indent=2),encoding="utf-8")
    return manifest

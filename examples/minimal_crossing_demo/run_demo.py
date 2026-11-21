#!/usr/bin/env python3
"""Build a five-particle synthetic dump example and run the crossing CLI."""
import csv
import hashlib
import os
import json
import shutil
import subprocess
import sys
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
OUT=ROOT/"examples"/"minimal_crossing_demo"
CASE=OUT/"cases"/"bankSlope_v6_Tf_U10_s1"
POST=CASE/"DEM"/"post"
EXPECTED=OUT/".demo-output"
sha=lambda path:hashlib.sha256(path.read_bytes()).hexdigest()

def write_dump(path,step,rows):
    with path.open("w",encoding="utf-8",newline="\n") as handle:
        handle.write("ITEM: TIMESTEP\n"+str(step)+"\n")
        handle.write("ITEM: NUMBER OF ATOMS\n"+str(len(rows))+"\n")
        handle.write("ITEM: BOX BOUNDS\n0 3\n0 3\n0 2\n")
        handle.write("ITEM: ATOMS id x y z\n")
        for row in rows:handle.write(" ".join(str(value) for value in row)+"\n")

def build_inputs():
    if CASE.exists():shutil.rmtree(CASE)
    POST.mkdir(parents=True)
    initial=[(1,1.5,0.8,0.1),(2,1.1,0.7,0.2),(3,1.4,0.8,0.3),(4,0.5,0.8,0.1),(5,2.5,0.8,0.1)]
    middle=[(1,1.5,0.5,0.05),(2,1.1,0.5,0.05),(3,1.4,0.6,0.2),(4,0.5,0.4,0.05),(5,2.5,0.8,0.1)]
    final=[(1,1.5,0.4,0.02),(2,1.1,0.4,0.02),(3,1.4,0.5,0.05),(4,0.5,0.4,0.02),(5,2.5,0.8,0.1)]
    for filename,step,rows in [("dump00000000.liggghts_run",0,initial),("dump01000000.liggghts_run",1000000,middle),("dump02000000.liggghts_run",2000000,final)]:
        write_dump(POST/filename,step,rows)

def main():
    build_inputs()
    if EXPECTED.exists():shutil.rmtree(EXPECTED)
    env=dict(os.environ, PYTHONHASHSEED="0")
    command=[sys.executable,str(ROOT/"scripts"/"extract_crossing_diagnostics.py"),"--cases-root",str(OUT/"cases"),
             "--output",str(EXPECTED),"--case","bankSlope_v6_Tf_U10_s1","--stride","1"]
    subprocess.run(command,cwd=ROOT,check=True,env=env)
    with (EXPECTED/"crossing_diagnostics_summary.csv").open(encoding="utf-8-sig",newline="") as handle:summary=list(csv.DictReader(handle))
    with (EXPECTED/"crossing_diagnostics_events.csv").open(encoding="utf-8-sig",newline="") as handle:events=list(csv.DictReader(handle))
    assert len(summary)==1 and len(events)==3
    assert summary[0]["source_particles_initial"]=="3" and summary[0]["first_crossing_count"]=="3"
    assert summary[0]["early_by_upper_bound_le_1s"]=="0" and summary[0]["late_by_lower_bound_ge_5s"]=="1"
    assert {int(e["particle_id"]) for e in events}=={1,2,3}
    by_id={int(e["particle_id"]):e for e in events}
    assert float(by_id[1]["first_detection_lower_s"])==0 and float(by_id[1]["first_detection_upper_s"])==5
    assert float(by_id[3]["first_detection_lower_s"])==5 and float(by_id[3]["first_detection_upper_s"])==10
    assert by_id[2]["initial_near_source_window_edge"]=="True"
    report={"schema":"channel-water-minimal-demo-qa/1","status":"PASS_SYNTHETIC_ANALYSIS_ONLY",
            "input_dump_count":3,"particles_per_dump":5,"source_particles":3,"first_crossing_events":3,
            "ignored_outside_source_particle_id":4,"never_crossed_particle_id":5,
            "output_files":{p.name:sha(p) for p in sorted(EXPECTED.iterdir()) if p.name != "crossing_diagnostics_manifest.json"},
            "output_directory":".demo-output (generated and gitignored)",
            "interpretation":"Synthetic parser/metric verification only; not a CFD–DEM simulation, scientific validation or frozen-envelope diagnosis."}
    (OUT/"demo_qa.json").write_text(json.dumps(report,indent=2)+"\n",encoding="utf-8")
    readme="""# Minimal crossing-analysis demo

Run from the repository root:

    python examples/minimal_crossing_demo/run_demo.py

The command builds three small synthetic LIGGGHTS dumps, runs the read-only crossing extractor and verifies summary/events CSV output. Five particles are used: three source particles cross, one outside-source particle is ignored, and one source particle never crosses.

This tests parser, first-event de-duplication, timing bounds and source-window filtering. It is not a CFD–DEM simulation, scientific validation or frozen-envelope diagnosis. Inputs and expected outputs are generated locally; no restricted data are used.
"""
    (OUT/"README.md").write_text(readme,encoding="utf-8")
    print(json.dumps(report))

if __name__=="__main__":main()

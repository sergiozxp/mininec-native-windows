import csv, math, pathlib, subprocess, sys, tempfile
exe = str(pathlib.Path(sys.argv[1]).resolve())
root = pathlib.Path(__file__).resolve().parents[1]
def run(text, dest, success=True):
    deck=dest.parent/(dest.name+".txt")
    deck.write_text(text)
    p=subprocess.run([exe,"--input",str(deck),"--output",str(dest),"--reference-impedance","75"],capture_output=True,text=True,timeout=120)
    assert (p.returncode==0)==success,(p.returncode,p.stdout,p.stderr)
def rows(path):
    with path.open() as f: return list(csv.DictReader(f))
with tempfile.TemporaryDirectory() as tmp:
    p=pathlib.Path(tmp)
    base="FREQ 14.2\nWIRE 1 40 -5 0 0 5 0 0 .001\nEXCITATION 20\n"
    run(base+"SWEEP .1 3\nTHETA 0 5 37\nPHI 0 10 37\n",p/"full")
    run(base+"SWEEP .1 3\nTHETA 20 5 7\nPHI 10 20 4\n",p/"partial")
    full=rows(p/"full"/"pattern.csv")
    partial=rows(p/"partial"/"pattern.csv")
    assert len(full)==3*37*37 and len(partial)==3*7*4
    idx={(r["frequency_MHz"],r["theta_deg"],r["phi_deg"]):r for r in full}
    for r in partial:
        q=idx[(r["frequency_MHz"],r["theta_deg"],r["phi_deg"])]
        assert abs(float(r["gain_total_dbi"])-float(q["gain_total_dbi"]))<1e-10
    params=rows(p/"full"/"parameters.csv")
    assert len(params)==3
    for r in params:
        R,X=map(float,(r["resistance_ohm"],r["reactance_ohm"]))
        gamma=abs((complex(R,X)-75)/(complex(R,X)+75))
        assert abs(float(r["reflection_coefficient_magnitude"])-gamma)<1e-12
        assert abs(float(r["vswr"])-(1+gamma)/(1-gamma))<1e-10
        assert 1<float(r["max_gain_dBi"])<4
    native=(p/"full"/"native_output.txt").read_text()
    assert native.count("PATTERN DATA")==3
    assert native.count("FREQUENCY (MHZ)")==3
    example=(root/"examples/dipolo_40m_mininec_ok.txt").read_text()
    run(example,p/"ground")
    ground=rows(p/"ground"/"pattern.csv")
    assert len(ground)==100*19*37
    assert len(rows(p/"ground"/"parameters.csv"))==100
    assert all(math.isfinite(float(r["gain_total_dbi"])) for r in ground)
    run(base+"THETA 0 5 37\nGROUND 13 .005 0\n",p/"bad",False)
    run(base+"THETA 0 5 19\nTHETA 0 5 19\n",p/"duplicate",False)
    run(base,p/"no_pattern")
    assert not (p/"no_pattern"/"pattern.csv").exists()
print("Export and grid regression passed")

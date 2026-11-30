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
    # Finite conductivity must affect the solution and be recomputed per frequency.
    geom="WIRE 1 40 -5 0 0 5 0 0 .001\nEXCITATION 20\nTHETA 0 5 37\nPHI 0 10 37\n"
    def z(row):
        return complex(float(row["resistance_ohm"]),float(row["reactance_ohm"]))
    run("FREQ 14.2\n"+geom,p/"pec")
    pec=rows(p/"pec"/"parameters.csv")[0]
    for material,sigma in [("copper",58000000),("aluminium",35000000)]:
        card=f"CONDUCTIVITY {sigma}\n"
        run("FREQ 14.2\n"+geom+card+"SWEEP .1 3\n",p/material)
        sweep=rows(p/material/"parameters.csv")
        assert len(sweep)==3
        assert abs(z(sweep[0])-z(pec))>1e-4
        assert float(sweep[0]["max_gain_dBi"])<float(pec["max_gain_dBi"])
        for i,row in enumerate(sweep):
            run(f"FREQ {row['frequency_MHz']}\n"+geom+card,p/f"{material}_{i}")
            single=rows(p/f"{material}_{i}"/"parameters.csv")[0]
            assert abs(z(row)-z(single))<1e-9
            assert abs(float(row["max_gain_dBi"])-float(single["max_gain_dBi"]))<1e-9
    for i,card in enumerate(["CONDUCTIVITY 0","CONDUCTIVITY -1","CONDUCTIVITY nan","CONDUCTIVITY inf","CONDUCTIVITY 58e6 extra","CONDUCTIVITY 58e6\nCONDUCTIVITY 35e6"]):
        run(base+card+"\n",p/f"bad_sigma_{i}",False)
print("Export, grid and conductivity regression passed")

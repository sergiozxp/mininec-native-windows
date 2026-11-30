"""Compare native TXT conductor support against pinned upstream PyMININEC.
Use independent single-frequency upstream runs (no skin-impedance cache reuse).
"""
import csv
import pathlib
import re
import subprocess
import sys
import tempfile

exe = str(pathlib.Path(sys.argv[1]).resolve())
number = r"[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[Ee][+-]?\d+)?"
impedance = re.compile(r"IMPEDANCE\s*=\s*\(\s*("+number+r")\s*,\s*("+number+r")\s*J\s*\)")
cases = [
    ("dipole", ["1 40 -5 0 6 5 0 6 .001"], 20, None),
    ("delta", ["1 29 -7 0 18.2 7 0 18.2 .001",
               "2 29 7 0 18.2 .5 0 6 .001",
               "3 29 -7 0 18.2 -.5 0 6 .001",
               "4 3 -.5 0 6 .5 0 6 .001"], 88, "13 .005 0"),
]
with tempfile.TemporaryDirectory() as tmp:
    root = pathlib.Path(tmp)
    for name, wires, pulse, ground in cases:
        for material, sigma in [("PEC", None), ("Cu",58000000), ("Al",35000000)]:
            path = root / f"{name}_{material}.txt"
            out = path.with_suffix("")
            lines = ["FREQ 3", "SWEEP 13.5 3"] + ["WIRE "+w for w in wires] + [f"EXCITATION {pulse}"]
            if ground: lines.append("GROUND "+ground)
            if sigma: lines.append(f"CONDUCTIVITY {sigma}")
            path.write_text("\n".join(lines)+"\n")
            subprocess.run([exe,"--input",str(path),"--output",str(out)],check=True,timeout=120)
            with (out/"parameters.csv").open() as f: rows=list(csv.DictReader(f))
            assert len(rows)==3
            for row in rows:
                freq=float(row["frequency_MHz"])
                args=["pymininec","-f",str(freq),f"--excitation-pulse={pulse}"]
                for w in wires: args.extend(["-w",",".join(w.split())])
                if ground: args.append("--medium="+",".join(ground.split()))
                if sigma: args.append(f"--skin-effect-conductivity={sigma}")
                result=subprocess.run(args,check=True,capture_output=True,text=True,timeout=120)
                match=impedance.search(result.stdout)
                assert match, result.stdout[-4000:]
                expected=complex(*map(float,match.groups()))
                actual=complex(float(row["resistance_ohm"]),float(row["reactance_ohm"]))
                error=abs(actual-expected)
                print(f"{name} {material} {freq:g} MHz native={actual} upstream={expected} error={error:.8g}",flush=True)
                # Upstream text is rounded; allow 0.002 ohm or 20 ppm.
                assert error <= max(.002,abs(expected)*2e-5),(name,material,freq,actual,expected)
print("Pinned upstream differential impedance validation passed")

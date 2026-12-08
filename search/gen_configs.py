#!/usr/bin/env python3
"""Write configs.txt: one flipsearch argument list per line (seed = line number + 1)."""
SAMPLE_N = [15, 16, 17, 18, 19, 20, 22, 24, 26, 28, 30, 32, 34, 36, 38, 40]
CLIMB_N = [15, 16, 17, 18, 19, 20, 22, 24, 26, 28, 30, 35, 40]
BIAS = {"flat": "", "deg45": "--b4 1 --b5 0.3", "deg4": "--b4 2.5 --b5 0.5", "k5": "--bk 1.0 --k7free"}
lines = []
for n in SAMPLE_N:
    for name, b in BIAS.items():
        for conn in ("", "--4c"):
            tag = f"sample_n{n}_{name}{'_4c' if conn else ''}"
            lines.append(f"{tag} --mode sample --n {n} --thin 10 {b} {conn}")
for tgt in "AVE":
    for n in CLIMB_N:
        for conn in ("", "--4c"):
            tag = f"climb{tgt}_n{n}{'_4c' if conn else ''}"
            lines.append(f"{tag} --mode climb --target {tgt} --n {n} --steps 20000 --T0 2 --T1 0.05 {conn}")
# adversarial restarts from the C_n(1,2,3)-type 6-regular triangulations, which
# are the hardest graphs known for the edge reading (|M| = 3 for n = 3 mod 4)
for tgt in "EV":
    for n in [19, 23, 27, 31, 35, 39]:
        lines.append(f"climb{tgt}_start6_n{n} --mode climb --target {tgt} --n {n} --start6 1 --steps 5000 --T0 0.5 --T1 0.05")
with open("configs.txt", "w") as f:
    for i, l in enumerate(lines):
        f.write(" ".join(l.split()) + f" --seed {i + 1}\n")
print(len(lines), "configs")

# Clean reproductions from Git archives

[Proof and instructions](../README.md) · [Zip builder](../../overlap/bundle.py)

Each stage ran after unzipping a freshly assembled archive in a temporary directory, with PYTHONPATH unset. These are internal reruns. Timings and the order of parallel output may vary.

| Stage | Source revision | Log |
|:---|:---|:---|
| angles | 5bfff9bb | [All three pairs of angular checks](angles.log) |
| constants | 5bfff9bb | [Constants, parameters and regression cases](constants.log) |
| local | 5bfff9bb | [Intervals and integers with seven workers](local.log) |
| radial | 6958b5bb | [Both radial checks and allocation examples](radial.log) |

The only change to the verification script between these revisions was the addition of the surplus calculation in the radial stage. Both local domain implementations give the same comparison before radial replacement. The final bound below 0.022327639050894 uses the rational in the radial stage. The input digest in the local log agrees with the paper.

The later addition of the [two-certificate comparison](../target.md) concerns a possible next step. It has no role in the bound proved here.

# P3 IDTxl PythonKraskovCMI Audit

This audit uses IDTxl v1.6.0's pure-Python `PythonKraskovCMI` estimator directly. It does not run the JIDT-backed estimator because Java is not available on the current machine.

| Scenario | Expected | Lag | IDTxl PythonKraskov NetTE | Direction | Match? | Cyclic-shift p (lag 2, nperm=300) |
|---|---|---:|---:|---|---|---:|
| sound_drives_body | sound→body | 1 | 0.0545 | sound→body | yes |  |
| sound_drives_body | sound→body | 2 | 0.5311 | sound→body | yes | 0.0033 |
| sound_drives_body | sound→body | 3 | 0.0661 | sound→body | yes |  |
| body_drives_sound | body→sound | 1 | -0.0925 | body→sound | yes |  |
| body_drives_sound | body→sound | 2 | -0.5301 | body→sound | yes | 0.0033 |
| body_drives_sound | body→sound | 3 | -0.0597 | body→sound | yes |  |
| independent | none | 1 | -0.0377 | body→sound | no |  |
| independent | none | 2 | -0.0081 | none | yes | 0.6944 |
| independent | none | 3 | -0.0107 | none | yes |  |

## Interpretation Boundary

- A matching sign at the synthetic lag reduces the risk that the binned result is purely a discretisation artefact.
- The nperm=300 cyclic-shift p-values are a local audit, not a definitive production significance test.
- A full JIDT-backed IDTxl or JIDT run remains a submission-strengthening step once Java is available.

## Local Execution State

- Python: 3.13.12
- IDTxl revision: 8d3dacfabe92715e69032310dcb043d9a46d01b9
- Java executable: /usr/bin/java
- Java available: False
- Java stderr: The operation couldn’t be completed. Unable to locate a Java Runtime.
- JIDT status: not_executed_java_unavailable

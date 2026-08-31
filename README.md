# An-Exact-Method-for-System-Reliability-Assessment

MATLAB/Octave implementation of an exact method for assessing the reliability
(and confidence lower bounds) of a series system whose components follow
exponential, Weibull and lognormal lifetime distributions.

## Layout

- `New-code/` – main implementation (Lagrange-Newton algorithm, kernel-density
  based score functions, Monte-Carlo fiducial sampling).
- `Series-system-3-exponential/` – variant for a 3-component exponential series system.

## Requirements

The code runs under MATLAB (Statistics Toolbox) or GNU Octave with the
`statistics` package. On Debian/Ubuntu:

```bash
sudo apt-get update
sudo apt-get install -y octave octave-statistics
```

The Cloud Agent environment is configured in `.cursor/environment.json`, which
installs these packages automatically.

## Running

From the `New-code/` directory:

```bash
octave --eval "pkg load statistics; source('Untitled.m'); \
  printf('c=%.4f  R_L=%.4f\n', c, R_L)"
```

Key scripts:

- `Untitled.m` – full algorithm on a single simulated data set.
- `main2.m`, `main3.m`, `main4.m` – Monte-Carlo studies (1000 replications).
- `test.m` – alternative solve via `fmincon` (requires MATLAB Optimization Toolbox).

Note: the `.m` source files contain GBK-encoded Chinese comments; Octave prints
harmless "Invalid UTF-8" warnings when parsing them.

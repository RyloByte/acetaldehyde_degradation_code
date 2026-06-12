# CLARK Environment Manifest

This manifest captures the current software state of the `clark` mamba environment (`/home/ryan/mambaforge-pypy3/envs/clark`). Regenerate any of the artifacts below from the repo root:

```bash
mamba env export -n clark > clark_env_export.yml
mamba run -n clark python -m pip list --format=freeze > clark_pip_freeze.txt
mamba run -n clark Rscript -e "ip <- installed.packages()[, c('Package','Version')]; write.table(ip, 'clark_r_packages.tsv', sep='\t', row.names=FALSE, quote=FALSE)"
```

## Included artifacts
- `clark_env_export.yml`: Full conda/mamba environment export including Python, R, system libraries, channels, and prefix.
- `clark_pip_freeze.txt`: Pip-installed Python packages with versions inside the `clark` env.
- `clark_r_packages.tsv`: All R packages visible to the `clark` env with their versions.

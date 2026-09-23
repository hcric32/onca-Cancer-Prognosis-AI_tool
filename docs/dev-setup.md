# Developer setup (WSL2)

1. Install pixi inside WSL2: `curl -fsSL https://pixi.sh/install.sh | sh`
2. Keep environments out of OneDrive: `pixi config set --global detached-environments true`
3. `cd /mnt/c/Users/Harry/OneDrive/Desktop/ideas/onca && pixi install`
4. Checks: `pixi run lint && pixi run typecheck && pixi run test`
5. Data lives in `ONCA_DATA_DIR` (default `~/onca-data`) — never inside the repo or OneDrive.
6. R back-end (academic licence): `ONCA_ACCEPT_DREWS_LICENCE=academic pixi run install-drews`

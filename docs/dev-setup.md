# Developer setup (WSL2)

1. Install pixi inside WSL2: `curl -fsSL https://pixi.sh/install.sh | sh`
2. Keep environments out of OneDrive: `pixi config set --global detached-environments true`
3. `cd /mnt/c/Users/Harry/OneDrive/Desktop/ideas/onca && pixi install`
4. Checks: `pixi run lint && pixi run typecheck && pixi run test`
5. Data lives in `ONCA_DATA_DIR` (default `~/onca-data`) — never inside the repo or OneDrive.
6. R back-end (academic licence): `ONCA_ACCEPT_DREWS_LICENCE=academic pixi run install-drews`
7. Validation data (optional, outside the repository): `pixi run onca validation fetch` downloads the TCGA PanCanAtlas files. `pixi run onca validation fetch-pairs` downloads the 12 pre-registered GDC tumour pairs (MD5-verified) into `ONCA_DATA_DIR/validation/gdc_pairs`; `tests/compare/test_real_data.py` needs it and is run with `pixi run pytest -m reference tests/compare`.
8. Browser interface: run `pixi run onca ui --no-browser` in WSL2 and open the printed `http://127.0.0.1:<port>/?token=...` link in the Windows browser (WSL2 forwards `localhost`). If port 8765 is taken, the next free port is used and printed. Without `--no-browser`, Onca tries `wslview`, then `explorer.exe`. A tab left over from an earlier run shows "Onca was restarted"; open the new link. For a manual check use a throwaway `ONCA_DATA_DIR` with a synthetic analysis so nothing real is touched.

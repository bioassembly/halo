PYTHON ?= python3
PORT ?= 8000
PY := .venv/bin/python
export ASTRO_TELEMETRY_DISABLED := 1
WEB_SOURCES := $(shell find frontend/src frontend/public -type f) frontend/astro.config.mjs frontend/tsconfig.json

.PHONY: run setup test pages polish polish-check polish-status atlas-polish atlas-polish-status
run: setup
	$(PY) -m uvicorn backend.app.main:app --host 127.0.0.1 --port $(PORT)

setup: .venv/.halo-ready frontend/dist/.halo-ready

.venv/.halo-ready: backend/requirements.txt
	test -x $(PY) || $(PYTHON) -m venv .venv
	$(PY) -m ensurepip
	$(PY) -m pip install -r backend/requirements.txt
	touch $@

frontend/node_modules/.halo-ready: frontend/package.json frontend/package-lock.json
	npm ci --prefix frontend --no-audit --no-fund
	touch $@

frontend/dist/.halo-ready: frontend/node_modules/.halo-ready $(WEB_SOURCES)
	npm run --prefix frontend build
	touch $@

test: setup
	$(PY) scripts/verify_manifest.py
	$(PY) -m pytest -q backend/tests scripts/test_polish.py
	npm run --prefix frontend typecheck
	npm run --prefix frontend smoke:browser

pages: .venv/.halo-ready frontend/node_modules/.halo-ready
	PUBLIC_HALO_PAGES=true npm run --prefix frontend build -- --outDir pages-dist
	$(PY) -m backend.app.services.pages_snapshot frontend/pages-dist/data

polish:
	$(PYTHON) scripts/polish.py

polish-check:
	$(PYTHON) scripts/polish.py --check-only

polish-status:
	@$(PYTHON) scripts/polish.py --status

atlas-polish:
	$(PYTHON) scripts/polish.py --brief docs/atlas-improvements.md

atlas-polish-status:
	@$(PYTHON) scripts/polish.py --brief docs/atlas-improvements.md --status

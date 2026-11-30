FROM node:22-alpine AS web
WORKDIR /web
ENV ASTRO_TELEMETRY_DISABLED=1
COPY frontend/package*.json ./
RUN npm ci --no-audit --no-fund
COPY frontend/ ./
RUN npm run build

FROM python:3.12-slim
WORKDIR /srv
COPY backend/requirements.txt ./
RUN pip install --no-cache-dir -r requirements.txt
COPY VERSION ./VERSION
COPY backend/ ./backend/
COPY data/seed/ ./data/seed/
COPY data/sources/ ./data/sources/
COPY ontology/ ./ontology/
COPY --from=web /web/dist ./frontend/dist/
ENV HALO_DB_PATH=/state/halo_state.db
EXPOSE 8000
CMD ["python", "-m", "uvicorn", "backend.app.main:app", "--host", "0.0.0.0", "--port", "8000"]

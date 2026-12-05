# BarcodeID — Streamlit web app (Identify + Build Database)
# Pure-Python stack (streamlit / pandas / numpy) → slim base, no build toolchain.
FROM python:3.11-slim@sha256:0dd364ba7e10242f07755449e3a3d0e35f9efd987952737b90def6709ab0c5ce

ENV PYTHONUNBUFFERED=1 \
    PYTHONDONTWRITEBYTECODE=1 \
    PIP_NO_CACHE_DIR=1 \
    STREAMLIT_SERVER_HEADLESS=true \
    STREAMLIT_BROWSER_GATHER_USAGE_STATS=false

WORKDIR /app

# Install deps first so the layer caches when only app code changes.
COPY requirements.lock .
RUN pip install --no-cache-dir --require-hashes -r requirements.lock

# App code + shipped reference database (index / models / data / examples).
COPY . .

# Run as an unprivileged user; give it ownership of the writable workspace.
RUN useradd --create-home appuser \
    && mkdir -p /app/workspace \
    && chown -R appuser:appuser /app
USER appuser

EXPOSE 8501

# Streamlit exposes a health endpoint; use it so orchestrators know when it is live.
HEALTHCHECK --interval=30s --timeout=5s --start-period=20s --retries=3 \
    CMD python -c "import urllib.request,sys; \
        sys.exit(0 if urllib.request.urlopen('http://localhost:8501/_stcore/health').read()==b'ok' else 1)"

CMD ["streamlit", "run", "app.py", "--server.address=0.0.0.0", "--server.port=8501"]

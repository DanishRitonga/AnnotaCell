FROM python:3.13-slim

ENV PYTHONDONTWRITEBYTECODE=1 \
    PIP_NO_CACHE_DIR=1 \
    OMP_NUM_THREADS=2 \
    OPENBLAS_NUM_THREADS=2 \
    MKL_NUM_THREADS=2 \
    STREAMLIT_SERVER_HEADLESS=true \
    STREAMLIT_BROWSER_GATHER_USAGE_STATS=false \
    CELLXGENE_DB=/data/cellxgene.sqlite

RUN apt-get update \
    && apt-get install -y --no-install-recommends ca-certificates curl \
    && rm -rf /var/lib/apt/lists/*

WORKDIR /app
# Sync includes the local packages the app imports: prediction/ and dataIngestion/
COPY requirements.txt .
RUN pip install -r requirements.txt

COPY . .
RUN mkdir -p /data

EXPOSE 7860
HEALTHCHECK CMD curl -fsS http://localhost:7860/_stcore/health || exit 1
CMD ["sh", "-c", "python -m backend.fetch_cache && exec streamlit run backend/app.py --server.port=7860 --server.address=0.0.0.0"]

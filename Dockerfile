#   docker build -t fhp .
#   docker run --rm -p 8765:8765 fhp
#   затем открыть в браузере http://127.0.0.1:8765/
FROM python:3.12-slim

RUN apt-get update \
    && apt-get install -y --no-install-recommends g++ \
    && rm -rf /var/lib/apt/lists/*

RUN pip install --no-cache-dir numpy pandas matplotlib scipy

WORKDIR /app
COPY src/ ./src/

ENV FHP_GPP=g++ \
    FHP_HOST=0.0.0.0 \
    FHP_NO_BROWSER=1 \
    MPLBACKEND=Agg \
    PYTHONIOENCODING=utf-8 \
    PYTHONUNBUFFERED=1

EXPOSE 8765
VOLUME ["/app/runs"]

CMD ["python", "src/run_pipeline.py"]

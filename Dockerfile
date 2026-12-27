FROM python:3.12-slim

RUN pip install --no-cache-dir "uv>=0.11,<1"

WORKDIR /app

# Dependencies first, so a code change does not download them again
COPY pyproject.toml uv.lock ./
RUN uv sync --frozen --no-cache --no-dev --no-install-project

COPY . .
RUN uv sync --frozen --no-cache --no-dev

RUN useradd --create-home app
USER app

ENTRYPOINT ["/app/.venv/bin/materials-project-mcp"]

CREATE TABLE IF NOT EXISTS upload_usage (
    day TEXT PRIMARY KEY,
    uploads INTEGER NOT NULL CHECK (uploads >= 0),
    bytes INTEGER NOT NULL CHECK (bytes >= 0)
);

-- Uploads remain disabled until existing bucket contents are accounted for.
CREATE TABLE IF NOT EXISTS upload_storage_baseline (
    id INTEGER PRIMARY KEY CHECK (id = 1),
    bytes INTEGER NOT NULL CHECK (bytes >= 0),
    initialized_at TEXT NOT NULL
);

CREATE TABLE IF NOT EXISTS upload_attempts (
    minute TEXT PRIMARY KEY,
    requests INTEGER NOT NULL CHECK (requests >= 0)
);

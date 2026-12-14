#!/usr/bin/env bash
# Normalize and stage source headers. See --help for read-only and annual modes.
exec python3 "$(dirname "$0")/maketools/normalize_headers.py" "$@"

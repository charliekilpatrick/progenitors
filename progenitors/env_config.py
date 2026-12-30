"""
Environment variable configuration and validation.

All authentication (API keys, tokens, passwords) is read from environment
variables. Call validate_env() at pipeline start to fail fast with clear
messages if required variables are missing.

Settings: env var names and descriptions live in progenitors/settings/env_config.py
"""
import logging
import os
import sys

from .settings.env_config import (
    ENV_BY_FEATURE,
    ENV_DESCRIPTIONS,
    ENV_EXAMPLE_SCRIPT,
)

logger = logging.getLogger(__name__)


def get_env(key, default=""):
    """Return environment variable value or default. Use for building params."""
    return os.environ.get(key, default)


def validate_metadata_dir(directory):
    """
    Exit with a clear message if the metadata cache is a link to nowhere.

    The repository tracks ``progenitors/metadata`` as a link to the
    maintainer's data disk. Elsewhere, or when that disk is not mounted, the
    run would otherwise fail only when it saves.
    """
    if os.path.islink(directory) and not os.path.exists(directory):
        logger.error(
            "Metadata directory %s links to %s, which does not exist. Set "
            "PROGENITORS_METADATA_DIR to a directory for the cache, or mount "
            "that disk.",
            directory,
            os.readlink(directory),
        )
        sys.exit(1)


def validate_env(features):
    """
    Check that all environment variables required for the given features are set.

    Args:
        features: Iterable of feature names (e.g. 'sheets', 'sheets_write', 'yse',
            'tns', 'ads', 'email'). ``sheets`` is the spreadsheet id used for the
            public CSV download. ``sheets_write`` is the service-account key used
            only when uploading.

    Exits with code 1 and prints missing variables if any are missing or empty.
    """
    required = []
    for f in features:
        required.extend(ENV_BY_FEATURE.get(f, []))
    required = list(dict.fromkeys(required))  # preserve order, no duplicates

    missing = [k for k in required if not (get_env(k) or "").strip()]
    if missing:
        lines = [
            "Missing required environment variables:",
            "",
        ]
        for k in missing:
            desc = ENV_DESCRIPTIONS.get(k, k)
            lines.append(f"  {k}")
            lines.append(f"    -> {desc}")
        lines.append("")
        lines.append("Set them in your shell or use the example script:")
        lines.append(f"  {ENV_EXAMPLE_SCRIPT}")
        lines.append("")
        logger.error("%s", "\n".join(lines))
        sys.exit(1)

    if "sheets_write" in features:
        key_path = (get_env("PROGENITORS_SERVICE_ACCOUNT_JSON") or "").strip()
        if key_path and not os.path.isfile(key_path):
            logger.error(
                "Google Sheets service-account key not found: %s. "
                "Create a service account with the Sheets API enabled, download "
                "its JSON key, and share the spreadsheet with that account as Editor.",
                key_path,
            )
            sys.exit(1)

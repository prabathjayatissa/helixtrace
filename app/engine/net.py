"""Shared outbound HTTP/TLS helpers.

Python installs on macOS often ship without a default CA bundle, so prefer
certifi, then the operating system's bundle, and only then the stdlib default.
"""

from __future__ import annotations

import os
import ssl

SYSTEM_CA_BUNDLES = (
    "/etc/ssl/cert.pem",
    "/etc/ssl/certs/ca-certificates.crt",
    "/etc/pki/tls/certs/ca-bundle.crt",
)


def ssl_context() -> ssl.SSLContext:
    try:
        import certifi

        return ssl.create_default_context(cafile=certifi.where())
    except Exception:
        pass
    for bundle in SYSTEM_CA_BUNDLES:
        if os.path.exists(bundle):
            try:
                return ssl.create_default_context(cafile=bundle)
            except Exception:
                continue
    return ssl.create_default_context()

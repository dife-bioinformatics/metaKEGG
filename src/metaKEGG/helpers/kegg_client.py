from datetime import datetime, timezone
from email.utils import parsedate_to_datetime
from io import BytesIO
from threading import Lock
import time

from PIL import Image
import requests


KEGG_GET = "https://rest.kegg.jp/get"
_REQUEST_INTERVAL = 1 / 3
_RETRY_STATUSES = {429, 500, 502, 503, 504}
_MAX_RETRY_DELAY = 10
_request_lock = Lock()
_last_request = float("-inf")


def _pace_request():
    global _last_request
    with _request_lock:
        wait = _last_request + _REQUEST_INTERVAL - time.monotonic()
        if wait > 0:
            time.sleep(wait)
        _last_request = time.monotonic()


def _retry_delay(response, attempt):
    if response is not None and "Retry-After" in response.headers:
        value = response.headers["Retry-After"].strip()
        if value.isdecimal():
            return float(value)
        try:
            retry_at = parsedate_to_datetime(value)
            if retry_at.tzinfo is None:
                retry_at = retry_at.replace(tzinfo=timezone.utc)
            return max(0, (retry_at - datetime.now(timezone.utc)).total_seconds())
        except (ValueError, TypeError, OverflowError):
            pass
    return 0.5 * (attempt + 1)


def fetch(url, pathway_id, asset):
    """Download one KEGG asset with timeouts and bounded retries."""
    for attempt in range(3):
        _pace_request()
        try:
            with requests.get(url, timeout=(5, 30)) as response:
                response.raise_for_status()
                return response.content
        except requests.RequestException as error:
            response = error.response
            retryable = (
                response is not None and response.status_code in _RETRY_STATUSES
                or isinstance(error, (requests.Timeout, requests.ConnectionError))
                and not isinstance(error, requests.exceptions.SSLError)
            )
            message = f"Could not download {asset} for KEGG pathway '{pathway_id}': {error}"
            if not retryable or attempt == 2:
                raise RuntimeError(message) from error
            delay = _retry_delay(response, attempt)
            if delay > _MAX_RETRY_DELAY:
                raise RuntimeError(f"{message}. KEGG requested a retry after {delay:g} seconds.") from error
            time.sleep(delay)


def fetch_image(url, pathway_id, asset):
    data = fetch(url, pathway_id, asset)
    try:
        with Image.open(BytesIO(data)) as image:
            image.verify()
    except (OSError, SyntaxError, ValueError) as error:
        raise ValueError(f"KEGG returned an invalid {asset} for pathway '{pathway_id}'.") from error
    return data

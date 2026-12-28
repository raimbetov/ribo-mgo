"""UniProt GET shared by apply_user_reviews.py and merge_final_datasets.py.

Waits out rate limits (HTTP 429, about 100 requests/minute) and transient
errors, then raises. A failed lookup must never pass for an empty answer: that
would record "no reviewed entry" for a protein that has one.
"""
import json
import time
import urllib.error
import urllib.request

ATTEMPTS = 6
DEFAULT_WAIT = 60.0


class UniProtUnavailable(RuntimeError):
    pass


def get_json(url, timeout=60, attempts=ATTEMPTS):
    problem = ""
    for attempt in range(attempts):
        wait = 2.0 * (attempt + 1)
        try:
            with urllib.request.urlopen(url, timeout=timeout) as fh:
                return json.load(fh)
        except urllib.error.HTTPError as exc:
            problem = f"HTTP {exc.code}"
            if exc.code == 429:
                try:
                    wait = max(0.0, float(exc.headers.get("Retry-After", "")))
                except ValueError:
                    wait = DEFAULT_WAIT
            elif exc.code < 500:
                break
        except (OSError, ValueError) as exc:
            problem = str(exc)
        if attempt + 1 < attempts:
            time.sleep(wait)
    raise UniProtUnavailable(f"UniProt request failed ({problem}): {url}")

#!/usr/bin/env python3
"""Lists object names held by fake_gcs.py, optionally only those matching a pattern."""
import json
import re
import sys
import urllib.request

opener = urllib.request.build_opener(urllib.request.ProxyHandler({}))
names = json.load(opener.open(sys.argv[1] + "/_objects", timeout=5))
pattern = re.compile(sys.argv[2] if len(sys.argv) > 2 else "")
print("\n".join(sorted(n for n in names if pattern.search(n))), end="\n" if names else "")

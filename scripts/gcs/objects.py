#!/usr/bin/env python3
"""Lists object names held by fake_gcs.py, optionally only those matching a pattern.

usage: objects.py URL [PATTERN]
       objects.py URL --with TEXT                   only those that contain it
       objects.py URL --copy PREFIX OTHER_PREFIX    copies objects within the server"""
import json
import re
import sys
import urllib.parse
import urllib.request

opener = urllib.request.build_opener(urllib.request.ProxyHandler({}))
if sys.argv[2:3] == ["--copy"]:
    query = urllib.parse.urlencode({"from": sys.argv[3], "to": sys.argv[4]})
    opener.open(f"{sys.argv[1]}/_copy?{query}", timeout=5).read()
    sys.exit()
path, pattern = "/_objects", ""
if sys.argv[2:3] == ["--with"]:
    path = "/_grep?" + urllib.parse.urlencode({"text": sys.argv[3]})
elif len(sys.argv) > 2:
    pattern = sys.argv[2]
names = json.load(opener.open(sys.argv[1] + path, timeout=5))
pattern = re.compile(pattern)
print("\n".join(sorted(n for n in names if pattern.search(n))), end="\n" if names else "")

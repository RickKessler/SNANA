#!/usr/bin/env python3
"""Count GitHub issues and pull requests per author for a repository.

Usage:
    python make_git_table_summary.py [--repo RickKessler/SNANA] [--out ~/snana_git_table.txt]
                              [--names]

Set GITHUB_TOKEN in the environment to avoid the anonymous rate limit
(60 requests/hour). --names also looks up each author's real name
(one extra API request per author).
"""
import argparse
import collections
import json
import os
import re
import sys
import urllib.error
import urllib.request

API = "https://api.github.com"

# Commits whose e-mail is not linked to a GitHub account are keyed by the
# commit author name; map those names to the person's GitHub login.
ALIASES = {
    "Justin Pierel": "jpierel14",
    "Justin Roberts-Pierel": "jpierel14",
    "David Jones": "djones1040",
    "Jonah Andrew Medoff": "jonahmedoff",
    "Jonah Medoff": "jonahmedoff",
    "Justin": "jpierel14",
    "Rujuta Purohit": "rujutapurohit",
    "Rebecca Chen": "rebeccachen0",
    "bastien carreres": "bastiencarreres",
    "Richard Kessler": "RickKessler",
    "Mi Dai": "mi-dai",
    "Gautham Narayan": "gnarayan",
    "Heather Kelly": "heather999",  # uncertain
    "Ayan Mitra": "am610",
    "Amanda Rose Wasserman": "AmandaWasserman",
    "Jaemyoung Lee": "jasonlee17",
    "Erik Peterson": "erikpeterson23",
    "Cole Foxon Meldorf": "ColeFMeldorf",
    "Georgie Taylor": "geotaylo",
    "Kevin Xueping Wang": "KevinXWang613",
    "Masao Sako": "masaosako",
    "Matthew James Peter Grayling": "mattgrayling",
}


def get(url, token, want_next=False):
    req = urllib.request.Request(url, headers={
        "Accept": "application/vnd.github+json",
        "User-Agent": "git-table-script",
        **({"Authorization": f"Bearer {token}"} if token else {}),
    })
    try:
        r = urllib.request.urlopen(req, timeout=60)
    except urllib.error.HTTPError as e:
        if e.code == 403 and e.headers.get("X-RateLimit-Remaining") == "0":
            sys.exit("GitHub API rate limit exceeded. Set GITHUB_TOKEN "
                     "(5000 requests/hour) or wait for the limit to reset.")
        raise
    with r:
        data = json.load(r)
        if not want_next:
            return data
        nxt = None
        for part in (r.headers.get("Link") or "").split(","):
            if 'rel="next"' in part:
                nxt = part[part.index("<") + 1:part.index(">")]
        return data, nxt


def fetch_all(repo, token):
    """All issues + PRs (state=all). The issues endpoint returns both;
    PRs carry a 'pull_request' key."""
    url, items = f"{API}/repos/{repo}/issues?state=all&per_page=100", []
    while url:  # follow Link rel="next" (cursor pagination)
        batch, url = get(url, token, want_next=True)
        items += batch
    return items


def count_master_commits(repo, branch, token):
    """Commits per author on `branch`, skipping merge commits and commits that
    came from a PR (heuristic: message starts with 'Merge' or ends with '(#NNN)')."""
    n, url = collections.Counter(), f"{API}/repos/{repo}/commits?sha={branch}&per_page=100"
    while url:
        batch, url = get(url, token, want_next=True)
        for c in batch:
            msg = c["commit"]["message"].split("\n")[0]
            if len(c.get("parents", [])) > 1 or msg.startswith("Merge") \
                    or re.search(r"\(#\d+\)\s*$", msg):
                continue
            who = (c.get("author") or {}).get("login") or c["commit"]["author"]["name"]
            n[ALIASES.get(who, who)] += 1
    return n


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--repo", default="RickKessler/SNANA")
    ap.add_argument("--out", default=os.path.expanduser("~/snana_git_table.txt"))
    ap.add_argument("--branch", default="master")
    ap.add_argument("--names", action="store_true", help="add real names (extra API calls)")
    a = ap.parse_args()
    token = os.environ.get("GITHUB_TOKEN")

    n_issue, n_pr = collections.Counter(), collections.Counter()
    for it in fetch_all(a.repo, token):
        who = (it.get("user") or {}).get("login", "ghost")
        (n_pr if "pull_request" in it else n_issue)[who] += 1

    n_com = count_master_commits(a.repo, a.branch, token)

    people = sorted(set(n_issue) | set(n_pr) | set(n_com),
                    key=lambda p: (-(n_issue[p] + n_pr[p] + n_com[p]), p.lower()))

    label = {p: p for p in people}
    if a.names:
        for p in people:
            try:
                nm = get(f"{API}/users/{p}", token).get("name")
                if nm:
                    label[p] = f"{nm} ({p})"
            except Exception:
                pass

    w = max([len("Person")] + [len(label[p]) for p in people] + [len("TOTAL")])
    hdr = f"{'Person':<{w}}  {'Issues':>6}  {'PRs':>6}  {'Commits to master':>17}"
    sep = f"{'-' * w}  {'-' * 6}  {'-' * 6}  {'-' * 17}"
    lines = [f"Repository: {a.repo}", "", hdr, sep]
    lines += [f"{label[p]:<{w}}  {n_issue[p]:>6}  {n_pr[p]:>6}  {n_com[p]:>17}" for p in people]
    lines += [sep, f"{'TOTAL':<{w}}  {sum(n_issue.values()):>6}  {sum(n_pr.values()):>6}"
                   f"  {sum(n_com.values()):>17}"]
    text = "\n".join(lines) + "\n"
    with open(a.out, "w") as f:
        f.write(text)
    print(text)
    print(f"Written to {a.out}", file=sys.stderr)


if __name__ == "__main__":
    main()

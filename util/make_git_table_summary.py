#!/usr/bin/env python3
"""Count GitHub issues and pull requests per author for a repository.

Usage:
    python snana_git_table.py [--repo RickKessler/SNANA] [--out ~/snana_git_table.txt]
                              [--names]

Set GITHUB_TOKEN in the environment to avoid the anonymous rate limit
(60 requests/hour). --names also looks up each author's real name
(one extra API request per author).
"""
import argparse
import collections
import json
import os
import sys
import urllib.request

API = "https://api.github.com"


def get(url, token, want_next=False):
    req = urllib.request.Request(url, headers={
        "Accept": "application/vnd.github+json",
        "User-Agent": "git-table-script",
        **({"Authorization": f"Bearer {token}"} if token else {}),
    })
    with urllib.request.urlopen(req, timeout=60) as r:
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


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--repo", default="RickKessler/SNANA")
    ap.add_argument("--out", default=os.path.expanduser("~/snana_git_table.txt"))
    ap.add_argument("--names", action="store_true", help="add real names (extra API calls)")
    a = ap.parse_args()
    token = os.environ.get("GITHUB_TOKEN")

    n_issue, n_pr = collections.Counter(), collections.Counter()
    for it in fetch_all(a.repo, token):
        who = (it.get("user") or {}).get("login", "ghost")
        (n_pr if "pull_request" in it else n_issue)[who] += 1

    people = sorted(set(n_issue) | set(n_pr),
                    key=lambda p: (-(n_issue[p] + n_pr[p]), p.lower()))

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
    lines = [f"Repository: {a.repo}", "",
             f"{'Person':<{w}}  {'Issues':>6}  {'PRs':>6}",
             f"{'-' * w}  {'-' * 6}  {'-' * 6}"]
    lines += [f"{label[p]:<{w}}  {n_issue[p]:>6}  {n_pr[p]:>6}" for p in people]
    lines += [f"{'-' * w}  {'-' * 6}  {'-' * 6}",
              f"{'TOTAL':<{w}}  {sum(n_issue.values()):>6}  {sum(n_pr.values()):>6}"]
    text = "\n".join(lines) + "\n"
    with open(a.out, "w") as f:
        f.write(text)
    print(text)
    print(f"Written to {a.out}", file=sys.stderr)


if __name__ == "__main__":
    main()

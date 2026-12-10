# Plan: publish `vcid` to GitHub — PARTIALLY EXECUTED (local only)

Status: §2–3 DONE locally on 2026-12-08 (git init, .gitignore, safety gates, first commit).
**No remote exists; nothing pushed, nothing public.** §1 (auth), §4 (create remote + push),
§5 (verification) and §6 (DOI chain) await the user's go-ahead. Open decisions still unset:
D3 author identity (first commit uses placeholder `vcid <vcid@localhost>` — rewrite with
`git commit --amend --author="Name <user@users.noreply.github.com>"` before any push),
D4 license, D5 documents, D6 (transcript stays out of git, enforced in .gitignore).
Companion artefact: the session chat copy requested with this plan is written at
`PLANS/github-push-plan-transcript-2026-12-08.md` (exported from the Hermes session store,
fidelity notes in its header; gitignored per D6).

## 0. Decisions needed from you first (nothing else blocks)

| # | Decision | Recommendation | Why it matters |
|---|---|---|---|
| D1 | **Visibility** — private or public | **private**, flip later if desired | Public is scraped within seconds and irreversibly (events stream, crawlers, AI corpora). Private is one click to flip; the reverse does not un-take. |
| D2 | **Repo name** | `vcid` | Short; README already defines it ("deterministic ids for canonical paired repeat vectors"). |
| D3 | **Commit author identity** | your GitHub name + `users.noreply.github.com` address | Git stamps every commit; set locally (`git -c`/`--local`), never global config in this container. |
| D4 | **License** | needs *your* call (MIT = permissive; GPL-3.0 = copyleft; none = all rights reserved) | Legal surface, not technical; cannot be retro-decided cleanly once public. |
| D5 | **Include `documents/`?** (proof/result/guide PDFs, mathematicians companion, logo SVGs — currently outside `vcid/`) | yes, as `documents/` (~a few MB) | Makes the repo self-explaining; sizes quoted at execution time. |
| D6 | **Include the chat transcript in the pushed repo?** | **not by default** | The transcript contains your own messages; if the repo is ever public they become public too. Available in the tree regardless (it already sits in `PLANS/`); add it to the commit only on explicit request. |
| D7 | **Auth route** | **A — device flow** | B = deploy key (no install, one-repo scope) also fine; C = PAT routes a secret through chat — avoid. |

## 1. Authentication (no password ever touches chat or the sandbox)

- **A — device flow (recommended):**
  1. Install `gh` CLI into the persistent sandbox container (single static tarball from
     github.com/cli/release; **disclosed as the one install of this task**; survives `/new`).
  2. `gh auth login --hostname github.com --git-protocol https --scopes repo` run in a
     background terminal; it prints a one-time code (`XXXX-XXXX`) and the URL
     `https://github.com/login/device`.
  3. **You** open that URL in your own logged-in browser and enter the code (~15 min expiry).
     The token lands in the container's `gh` keyring only.
  4. `gh api user` to verify which account authenticated before creating anything.
- **B — deploy key (alternative):** `ssh-keygen -t ed25519` in the container; I hand you the
  *public* half (not a secret); you create the empty repo and add it as a write deploy key;
  remote is `git@github.com:<you>/vcid.git` (port 443 fallback `ssh.github.com` if 22 is blocked).
- Failsafe: if auth fails twice, stop and report — never retry-loop a device code.

## 2. Local repository construction (all inside `/workspace/repeats/vcid`)

1. `git init -b main` (no repo exists today).
2. Write `.gitignore`:
   ```
   /out/          # 15 GB generated tables; several files exceed GitHub's 100 MB hard limit
   /target/       # 228 MB build artefacts
   /scratch/      # TMPDIR used by oracle runs
   *.log
   build_err.txt
   test_err.txt
   .env
   ```
3. Optional (D5): `cp -r /workspace/repeats/documents documents/` in the same commit.
4. Add **`CITATION.cff`** at the repo root (cff-style 1.2): `title: vcid — deterministic ids for
   canonical paired repeat vectors`, author(s) with your name + ORCID if you have one, `version`
   omitted (the Zenodo agent takes the version from the release tag), `license: <D4>`,
   `repository-code: https://github.com/<you>/vcid`, `abstract` from README line 1.
   GitHub renders it as the repo's "How to cite" panel and the Zenodo agent harvests it as deposit
   metadata. **Use `CITATION.cff` *or* a `.zenodo.json`, never both** — when both exist Zenodo
   silently ignores `CITATION.cff` entirely.
5. Expected content: `src/` (316 KB, 17 modules), `tests/` (16 KB), `Cargo.toml`, `Cargo.lock`,
   `README.md`, `CITATION.cff`, `PLANS/` (32 KB + this plan + the transcript file), `.gitignore`,
   `LICENSE` (D4). Total ≈ 411 KB on disk → ~100 KB packed. Nothing approaches any size limit.

## 3. Pre-commit safety gates (run, then show output)

1. **Staged-list check:** `git add -A && git status --short` — confirm zero files from `out/`,
   `target/`, `scratch/` and that `git ls-files | xargs du -b | sort -n | tail` shows max ≪ 100 MB.
2. **Secret scan over the staged set:** grep for `BEGIN .*PRIVATE KEY`, `ghp_`, `github_pat_`,
   `AKIA`, `xox`, `secret`, `password` (tree is expected clean — only `/workspace` paths appear);
   zero hits required to proceed.
3. **Build/test gate on the exact tree:** `cargo test --release` — expect 86/86, zero warnings —
   so what lands on GitHub is the verified state, not a near-miss.
4. Commit with D3 identity: `git commit -m "vcid: deterministic ids for canonical paired repeat vectors"`
   (single initial commit is fine; history begins here).

## 4. Create remote and push

- Route A: `gh repo create vcid --private --source=. --push` (add `--description` from README line 1).
- Route B: you create the empty repo + deploy key; `git remote add origin …` then `git push -u origin main`.

## 5. Post-push verification (read-back, not trust-the-tool)

1. `git ls-remote origin` — remote `main` SHA equals local `git rev-parse main`.
2. `gh repo view --json visibility,defaultBranchRef,diskUsage` **and** the remote file list
   (`gh api repos/<you>/vcid/contents`) — confirm expected top-level entries, no `out/`.
3. `gh run list` (none expected) and a fetch of `README.md` raw URL to confirm rendering.
4. Report repo URL + commit SHA to you.

## 6. Publication day: scripted public-flip → release → Zenodo DOI

A DOI for a GitHub repo is minted by **Zenodo** (CERN; free, DataCite). Zenodo archives a
snapshot of the source **per GitHub release** and assigns a version DOI plus a concept DOI
(always resolves to the latest). The DOI can never be deleted or repointed once minted —
metadata is correctable afterwards, the archive is forever. Test the whole flow first at
**sandbox.zenodo.org** (throwaway DOIs, identical interface) if you want zero-stakes rehearsal.

### 6.1 One-time manual wiring (~3 minutes, browser only — no API exists for these two toggles)

1. Log in at zenodo.org **with the same GitHub account** (or connect it under profile →
   Accounts). If you have an ORCID, connect it too — it lands in the record's metadata.
2. The repo must be **public** to appear in Zenodo's list, so this step happens after §6.2(1)
   on first use: profile menu → **GitHub** → **Sync now** → toggle `vcid` on, and tick the
   **"auto-publish release"** preference. With auto-publish ON, each release goes straight from
   webhook to published record; with it OFF, the deposit lands as a draft and §6.2(3) is
   replaced by an authenticated publish call (needs a Zenodo personal access token —
   account settings → API tokens — a secret; prefer auto-publish to keep secrets out of scripts).

### 6.2 The scripted chain (everything after the wiring)

```bash
set -euo pipefail
OWNER=<you>; REPO=vcid

# 0. defensive: refuse to proceed if state isn't what we expect
[ "$(gh repo view $OWNER/$REPO --json visibility --jq .visibility)" = PRIVATE ] || exit 1
git rev-parse HEAD > /dev/null   # clean tree + §3 gates already passed on this SHA

# 1. public flip (irreversible in the scraping sense — this is the deliberate moment)
gh repo edit "$OWNER/$REPO" --visibility public --accept-visibility-change-consequences
[ "$(gh repo view $OWNER/$REPO --json visibility --jq .visibility)" = PUBLIC ] || exit 1

# 2. release → Zenodo webhook fires → record created and (auto-)published
gh release create v1.0.0 --title "vcid v1.0.0" \
  --notes "Deterministic ids for canonical paired repeat vectors. Exact-match, maximal tandem-repeat scan of GRCh38.p14; deterministic tract ids independent of thread count."

# 3. fetch the minted DOI back programmatically (webhook latency ~1–3 min; poll ≤10 min)
DOI=""
for i in $(seq 1 40); do
  sleep 15
  DOI=$(curl -s --get "https://zenodo.org/api/records" \
        --data-urlencode "q=github_repo:\"$OWNER/$REPO\"" \
        --data-urlencode "size=1" --data-urlencode "sort=mostrecent" \
      | python3 -c 'import sys,json;h=json.load(sys.stdin)["hits"]["hits"];print(h[0]["doi"] if h else "")')
  [ -n "$DOI" ] && break
done
[ -n "$DOI" ] || { echo "DOI not yet minted — check zenodo.org profile → GitHub"; exit 1; }
echo "minted: https://doi.org/$DOI"

# 4. write the identifier back (resolving the chicken-and-egg honestly:
#    the v1.0.0 zip cannot contain its own DOI; it appears in the tree from the next commit)
python3 - "$DOI" <<'PY'
import sys, pathlib
doi = sys.argv[1]
cff = pathlib.Path("CITATION.cff")
cff.write_text(cff.read_text().rstrip() + f"\ndoi: {doi}\n")
r = pathlib.Path("README.md")
badge = (f"[![DOI](https://zenodo.org/badge/DOI/{doi}.svg)](https://doi.org/{doi})\n\n")
r.write_text(badge + r.read_text())
PY
git add CITATION.cff README.md
git commit -m "docs: cite v1.0.0 via Zenodo DOI"
```

Notes on the chain, verified against current Zenodo docs:

- **Metadata precedence:** `.zenodo.json` > `CITATION.cff` > LICENSE; if both files exist,
  `CITATION.cff` is ignored — hence §2.4's "never both".
- The release zipball is a snapshot at the tag; a subsequent `v1.0.1` release mints a new
  version DOI under the same concept DOI (and its zip is the first artefact carrying the badge).
- You **cannot reserve** a DOI or learn it before the release triggers minting — polling (§6.2(3))
  is the correct acquisition pattern; the `github_repo` search field is what makes it scriptable.
- Verification by read-back, per project convention: `curl -s https://doi.org/api/handles/<DOI>`
  returns HTTP 200 with a Zenodo URL handler, and the record page lists the GitHub release as
  its source. Report DOI + record id before claiming done.
- After publication, record metadata (authors, keywords, license spelling) stays editable on the
  record page within limits; the archived zip never changes.

## 7. Aftercare

- The public flip is §6.2(1) — treat it as the single deliberate, irreversible moment: re-run the
  §3 secret scan on the *current* HEAD first, set the GitHub "train models" opt-out in account
  settings, and accept that day-one scraping is unretractable (see transcript discussion).
- Rolling back a bad push (private case): delete the repo (`gh repo delete`) and rotate any
  credential that might have leaked; force-push is **not** an erasure mechanism.

## Cost/time estimate

Auth (A): ~2 min of your attention (typing one code) + ~1 min install. Everything after the
go-ahead: ≈ 5 minutes end-to-end. Downloads in this plan: the `gh` tarball (route A only).
Nothing else leaves or enters the sandbox that the project doesn't already have.

## Explicitly out of scope

- No push, repo creation, or install happens as part of *this* plan document.
- The transcript copy is written into `PLANS/` locally; whether it travels to GitHub is D6.
- `/workspace/repeats` sibling material (`genomes/`, `analysis/`, root `AGENTS.md`) stays out.

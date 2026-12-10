# Runbook: flip vcid public → GitHub release → Zenodo DOI

Status at writing: repo **PRIVATE**, `main` = `8453bfa`, **draft** release `v0.1.0`
(tag `v0.1.0`, not yet created as a ref — drafts materialise their tag on publish)
with asset `vcid.exe` (Windows x86_64, self-contained). Mechanism facts below were
verified against Zenodo help + community sources on 2026-12-10.

Design choice already made: the release is a **draft on purpose**. Zenodo's webhook
fires on the GitHub `release` event with action **published**; publishing a draft
produces exactly that event. So the order flip → wire Zenodo → publish draft cannot
miss the trigger.

## Phase 0 — pre-flight (sandbox, ~2 min, all reversible)

```bash
cd /workspace/repeats/vcid
git status --porcelain                      # must print nothing
cargo test --release                        # expect 95 passed / 0 failed / 1 ignored
git ls-files -z | xargs -0 grep -l -I -i -E \
  'BEGIN .*PRIVATE KEY|ghp_[A-Za-z0-9]|github_pat_|AKIA[A-Z0-9]|xox[abps]-' || echo SCAN-CLEAN
gh api user --jq .login                     # marktwh
```

Optional but wise, zero stakes: rehearse the whole chain once against
`sandbox.zenodo.org` (identical interface, throwaway DOIs that do not resolve).

Account setting worth checking in GitHub before a public flip: public-data
model-training opt-out (account settings → "Public data for model training" area).
It does not affect this procedure; it changes what happens to the code once public.

## Phase 1 — the flip (irreversible in the scraping sense)

```bash
set -euo pipefail
OWNER=marktwh; REPO=vcid
cd /workspace/repeats/vcid
gh repo edit $OWNER/$REPO --visibility public --accept-visibility-change-consequences
gh repo view $OWNER/$REPO --json visibility --jq .visibility   # must print PUBLIC
```

Day-one scraping by crawlers is unretractable from this moment (plan §7).

## Phase 2 — Zenodo wiring (browser only, ~3 min; no API exists for these toggles)

1. Go to zenodo.org → **Log in with GitHub** (same account; connect ORCID too if you have one).
2. Profile menu → **GitHub** → **Sync now**. `vcid` now appears (it could not before Phase 1).
3. Toggle `vcid` **on** — Zenodo installs a release webhook on the repo.
4. In the same page/repository options enable **auto-publish for new versions**
   (wording varies: "automatically publish versions uploaded from GitHub").
   With it ON, the next step goes webhook → published record directly. With it OFF,
   a draft deposit is created and you must press Publish on zenodo.org (or use an
   API token — avoid; extra secret).

## Phase 3 — publish the release (the trigger)

```bash
gh release edit v0.1.0 --draft=false
gh release view v0.1.0 --json isDraft --jq .isDraft    # must print false
git ls-remote --tags origin | grep v0.1.0              # tag ref now exists
```

The release webhook fires; Zenodo ingests a zipball snapshot of the tag and
(version-)publishes the record. Asset files (`vcid.exe`) travel with the release;
the record's own archived upload is the repository zipball.

## Phase 4 — fetch the minted DOI (poll ≤ 10 min; latency typically 1–3 min)

```bash
OWNER=marktwh; REPO=vcid; DOI=""
for i in $(seq 1 40); do
  sleep 15
  DOI=$(curl -s --get "https://zenodo.org/api/records" \
        --data-urlencode "q=github_repo:\"$OWNER/$REPO\"" \
        --data-urlencode "size=1" --data-urlencode "sort=mostrecent" \
      | python3 -c 'import sys,json;h=json.load(sys.stdin)["hits"]["hits"];print(h[0]["doi"] if h else "")')
  [ -n "$DOI" ] && break
done
echo "DOI: ${DOI:-NOT YET — check zenodo.org profile → GitHub}"
```

## Phase 5 — write the identifier back (resolves the chicken-and-egg honestly)

The v0.1.0 zipball cannot contain its own DOI; from the next commit it can:

```bash
cd /workspace/repeats/vcid
# DOI from Phase 4:
python3 - "$DOI" <<'PY'
import sys, pathlib
doi = sys.argv[1]
cff = pathlib.Path("CITATION.cff")
t = cff.read_text()
if "\ndoi:" not in t:
    cff.write_text(t.rstrip() + f"\ndoi: {doi}\n")
r = pathlib.Path("README.md")
if f"https://doi.org/{doi}" not in r.read_text():
    r.write_text(f"[![DOI](https://zenodo.org/badge/DOI/{doi}.svg)](https://doi.org/{doi})\n\n" + r.read_text())
PY
git add CITATION.cff README.md
git -c user.name=marktwh -c user.email=marktwh@users.noreply.github.com \
    commit -m "docs: cite v0.1.0 via Zenodo DOI"
git push origin main
```

## Phase 6 — verification by read-back (trust the read, not the tool)

```bash
curl -s "https://doi.org/api/handles/$DOI" | head -c 300    # HTTP 200 + Zenodo URL value
# record page lists the GitHub release as source; download its zipball and:
curl -sL "https://zenodo.org/records/<recid>/files/..." -o v010.zip
sha256sum v010.zip
# compare against GitHub's own archive for the same tag:
curl -sL "https://github.com/marktwh/vcid/archive/refs/tags/v0.1.0.tar.gz" -o v010.tar.gz
```

(Different archive formats will not hash equal; instead compare file inventories:
`unzip -l v010.zip | sort` vs `tar tzf v010.tar.gz | sort`.)

## Fallbacks

- **Webhook missed** (e.g. the release got published before Phase 2 wiring, or Zenodo
  hiccuped): Zenodo does not retro-scan old releases. Two fixes, in preference order:
  (a) re-trigger by editing the record via Zenodo's GitHub page (Sync now), then
  publish a `v0.1.1` release (patch bump is fine); (b) community-documented manual
  replay of the webhook payload (zenodo/zenodo#1463) — needs the webhook token from
  the repo's Zenodo settings; treat that token as a secret.
- **Wrong metadata**: record metadata stays editable after publish (authors, license
  spelling, keywords, communities). The archived zip never changes.
- **Do not** add a `.zenodo.json` later unless you *replace* `CITATION.cff`: when both
  exist Zenodo silently ignores `CITATION.cff` entirely.

## Facts to keep in mind

- DOIs, once minted, are **forever**. A withdrawn record becomes a tombstone, not a deletion.
- Flipping the repo back to private afterwards does **not** retract the Zenodo record.
- Each future release mints a new version DOI under one concept DOI (always → latest).
- Metadata precedence: `.zenodo.json` > `CITATION.cff`.

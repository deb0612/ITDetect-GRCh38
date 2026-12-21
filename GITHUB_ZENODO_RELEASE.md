# GitHub → Zenodo software DOI publishing guide

**PRE-PUBLICATION CHECKS:** The upstream MIT copyright notice has been verified and included in `LICENSE`; check author attribution and release ownership; ensure you have permission to publish additions; check scripts for environment-specific paths; no sensitive files should be added. Identify your preferred author(s) and ORCID in Zenodo.

## A. Publish GitHub repository (GitHub CLI example)

```bash
# Run from the extracted directory that contains README.md:
git init -b main
git add .
git commit -m 'Release ITDetect-GRCh38 v1.0.4-R01'
gh auth login
gh repo create ITDetect-GRCh38 --public --source . --remote origin --push
```

Alternatively use GitHub's website (New repository), then push the checked source with `git remote add origin https://github.com/YOUR_ACCOUNT/ITDetect-GRCh38.git && git push -u origin main`.

## B. Enable Zenodo archive integration BEFORE first release

1. Sign in at https://zenodo.org/ (ideally link ORCID).
2. Connect GitHub account through Zenodo profile, select GitHub.
3. Select `YOUR_ACCOUNT/ITDetect-GRCh38`, click Sync now if needed, toggle integration ON.
4. Review creators and licensing metadata carefully.

Official help: https://help.zenodo.org/docs/vcs/enable-repository/

## C. Create the GitHub release

```bash
gh release create v1.0.4-R01 --target main \
  --title 'ITDetect-GRCh38 v1.0.4-R01 — Net Insertion Length Correction' \
  --notes-file RELEASE_NOTES.md
```

Or create a Release from GitHub web UI with tag `v1.0.4-R01`. Avoid reusing a tag on an unrelated commit.

## D. Obtain the DOI

Open Zenodo integration, select the archived release and open its DOI. Zenodo assigns the DOI when the GitHub release is archived. Verify the software authors, MIT license, version and related original project before citing the DOI. Add the real DOI to the README only after it exists.

Official help: https://help.zenodo.org/docs/vcs/archive-software/vcs-upload/

**Do not fabricate or reserve a DOI by using the GitHub release flow.**

# FAIR / release checklist (maintainer)

Steps that publish something or need the maintainer's accounts. Nothing here
was done automatically: the 2026-12 maintenance branch only prepared the
files and tested the commands locally. Replace `0.2.0` with the release in
`VERSION`.

## 1. Before tagging

- [x] Push the ccp2tools commit pinned in `src/sconstructs/install_tools.py`
      (`CCP2TOOLS_COMMIT`) to <https://github.com/egaffo/ccp2tools>; if its
      hash changes (rebase/merge), update `CCP2TOOLS_COMMIT`. The Docker
      image and the CI `ccp2tools`/`docker` jobs download it from GitHub by
      default; the native installer falls back to a local clone
      (`CCP2TOOLS_LOCAL` or `../ccp2tools`), which only helps on machines
      that have one.
      (0.2.0: ccp2tools v0.3.1, `a3a1b35`, on GitHub.)
- [x] `CHANGELOG.md`: date of the release; `CITATION.cff` (`date-released`)
      and `codemeta.json` (`dateModified`): version and date. If the tag is
      made on another day, change the date in the three files.
- [x] Run the tests (`tests/`, see README, "Tests and test data") and the test
      dataset in the Docker image. (0.2.0: passed on commit `0dcb732`, with
      the 7 default circRNA methods; only documentation and metadata changed
      after it.)
- [x] Merge `dev` into `master` and push both: the tag goes on `master`.

## 2. Tag and archive

``` bash
git tag -a v0.2.0 -m "CirComPara2 0.2.0"
git push origin v0.2.0
```

- [x] Connect the GitHub repository to Zenodo (<https://zenodo.org/account/settings/github/>)
      before creating the GitHub release, so that the release gets a DOI;
      add the DOI to `CITATION.cff`, `codemeta.json` and the README.
- [ ] GitHub release from the tag, with the `CHANGELOG.md` section as notes.
- [ ] Register/update the bio.tools entry (<https://bio.tools>) with the new
      version, the DOI and the container image.

## 3. Docker image

Build from a clean checkout of the tag (the `docker` workflow of GitHub
Actions also builds and tests it on tags):

``` bash
git checkout v0.2.0
docker build --build-arg INSTALL_THREADS=8 \
    --build-arg VCS_REF=$(git rev-parse --short HEAD) \
    --build-arg BUILD_DATE=$(date -u +%Y-%m-%dT%H:%M:%SZ) \
    --build-arg IMAGE_TAG=egaffo/circompara2:v0.2.0 \
    -t egaffo/circompara2:v0.2.0 .
```

Test it on the test data as a non-root user (README, "Run from the Docker
image"), then publish.

Docker Hub:

``` bash
docker login
docker push egaffo/circompara2:v0.2.0
## optional: also move "latest"
docker tag egaffo/circompara2:v0.2.0 egaffo/circompara2:latest
docker push egaffo/circompara2:latest
```

GitHub Container Registry (needs a personal access token with
`write:packages`):

``` bash
echo $GHCR_TOKEN | docker login ghcr.io -u egaffo --password-stdin
docker tag egaffo/circompara2:v0.2.0 ghcr.io/egaffo/circompara2:v0.2.0
docker push ghcr.io/egaffo/circompara2:v0.2.0
```

After pushing, record the registry digest (it identifies the image content,
unlike the tag) in the release notes and in the README:

``` bash
docker image inspect --format '{{index .RepoDigests 0}}' egaffo/circompara2:v0.2.0
```

- [x] Update the image name/tag and the digest in the README ("Alternative installation",
      "Run from the Docker image": `circompara2:0.2.0` -> the published name).
- [ ] Optionally, an Apptainer/Singularity image for HPC users:
      `singularity build circompara2_0.2.0.sif docker://egaffo/circompara2:v0.2.0`.

## 4. Open FAIR items (see docs/IMPROVEMENT_PLAN.md, section 6)

- [x] DOI (Zenodo): 10.5281/zenodo.25260243 (all versions).
- [ ] bio.tools entry (above).
- [x] Full GPL-3.0 text in `LICENSE` (copyright notice in `COPYRIGHT`);
      `src/utils/python/fasta_len.py` and `QRE_finder.py` relicensed to
      GPL-3.0-or-later (decision D4).
- [x] ORCIDs in `CITATION.cff` (software author; authors of the article) and
      `codemeta.json` (software author).

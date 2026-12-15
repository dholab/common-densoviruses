# Reproducible execute-node environment

Build the image from this directory on a host with Apptainer:

```bash
apptainer build densovirus-sra-32783.sif Apptainer.def
apptainer test densovirus-sra-32783.sif
sha256sum densovirus-sra-32783.sif > densovirus-sra-32783.sif.sha256
```

The definition starts from the immutable `mambaorg/micromamba:2.3.3` multi-platform
manifest digest resolved on 2026-10-24 and installs exact tool versions from
`environment.yml`. The package solver may still select different dependency builds if
the channels change; preserve the built SIF and its checksum for the campaign.

Before production submission, run the integration smoke test inside the built image:

```bash
cd ../
apptainer exec container/densovirus-sra-32783.sif bash tests/test_worker_integration.sh
```

After that test passes inside the built image, copy the image and checksum to:

```text
/staging/groups/oconnor_group/32783/container/densovirus-sra-32783.sif
/staging/groups/oconnor_group/32783/container/densovirus-sra-32783.sif.sha256
```

Only then update the campaign's `container_image` to the staged SIF path. The SIF is a
staging artifact and must not be added to Git or copied into the experiment directory.

## EsViritu image and databases

The two-sample virus screen uses the separately pinned `EsViritu.def`. Its OCI manifest
digest resolves the Biocontainers EsViritu 1.3.4 image rather than a mutable tag, and the
recipe adds the checksum-pinned SRA Toolkit 3.4.1 needed to materialize each run. Provision
the image, EsViritu DB v3.2.4, and the combined T2T-CHM13v2.0/PhiX filter atomically with:

```bash
bash scripts/provision_esviritu_assets.sh \
  --staging-root /staging/groups/oconnor_group/32783/esviritu
```

The provisioner requires an explicit staging root, validates the official source digests,
tests the reported EsViritu version, generates SHA-256 sidecars for staged assets, and is
safe to rerun. The database, filter FASTA, and SIF remain in staging and are ignored by Git.

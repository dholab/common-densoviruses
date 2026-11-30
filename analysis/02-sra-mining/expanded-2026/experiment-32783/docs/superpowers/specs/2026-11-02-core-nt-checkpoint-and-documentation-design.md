# Core-nt checkpoint and durable experiment record

## Intent

Stop the exploratory core-nt campaign after one additional 24-run shard, then leave experiment 32783 understandable and reproducible without relying on chat history, access-point scratch state, or undocumented judgment calls.

## Decisions

- Allow the already-running `core-nt-002` process to finish, but prevent shards 003–032 from materializing.
- Treat the resulting 48 production runs plus the independently validated `ERR13760299` smoke result as a value-of-information checkpoint, not as a completed 768-run survey.
- Resume core-nt only for a defined biological question after a novel call survives competitive direct mapping, breadth and deduplication checks, batch review, and ancient-DNA damage assessment.
- Make `32783.md` the experiment's durable entry point. Keep methods and interpretations in question-specific Markdown files linked from that entry point.
- Keep source, compact tables, manifests, checksums, and documentation in Git. Keep BAM, tar, container, database, and other large binary artifacts out of Git.
- Deposit final analysis artifacts and the Markdown hierarchy in experiment 32783's LabKey `@files` area through credential-safe WebDAV, with a checksum manifest. Runtime databases may remain external when they are immutable, independently identified, and impractical to duplicate; their identities and locations must be recorded.

## Required record

The final record must distinguish observed facts from interpretations; identify software, database, container, method, campaign, and checksum identities; explain why the full core-nt campaign stopped; state limitations of capture-enriched ancient-DNA taxonomic classification; give authoritative paths for Git, staging, and LabKey; and identify which analyses are complete, checkpointed, or intentionally not pursued.

## Approaches considered

1. Complete all 768 core-nt classifications. Rejected because dual-pass EsViritu already provides the cohort-wide viral screen, while core-nt adds high resource and interpretation costs to capture-conditioned libraries.
2. Stop immediately. Rejected because shard 002 was already running and had incurred the large database-transfer cost.
3. Finish shard 002, validate a 48-run checkpoint, then stop automatically. Selected unanimously by the metagenomics, ancient-DNA, and experimental-design/CHTC panel and approved by the user.

## Completion criteria

- Shard 002 has a terminal successful outcome and all 24 result packages validate independently.
- Shard 003 never materializes, and remaining factory work is removed or left in an explicitly documented non-running state.
- Compact reconciliation and interpretation cover the 48-run checkpoint plus `ERR13760299`.
- The Markdown hierarchy has a single clear entry point and valid relative links.
- Git contains no unintended large or binary artifacts.
- The LabKey upload is authenticated to the expected account, checksum-verified after transfer, and documented without storing credentials.

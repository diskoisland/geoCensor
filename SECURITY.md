# Security

Report a suspected vulnerability privately to the maintainer using the contact
address in DESCRIPTION. Do not include credentials, unpublished research or
private sample records in a public issue. Include the affected version, source
commit, a minimal reproduction and the impact you observed.

Use a maintained R runtime and obtain geoCensor and datasets from reviewed
sources. R serialization files and package installation are trusted-code
boundaries: do not load an unknown RDS file merely because a nearby manifest
contains a checksum. Checksums establish byte identity relative to a trusted
reference; they do not establish authorship or safety.

Repository checks use reviewed Action commits and read-only workflow tokens.
The workflow-policy guard covers a small declared policy; it cannot certify
repository or dependency security. Compatibility results, numerical regression
tests, source provenance and security review answer different questions.

See [the maintenance guide](docs/security-maintenance.md) for dependency/pin
updates, evidence retention and release review. Repository settings, credentials,
merges and releases require explicit maintainer approval.

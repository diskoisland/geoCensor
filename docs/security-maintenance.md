# Security maintenance

Keep security changes separate from statistical changes. Do not change
estimators, qualifier/censoring interpretation, spatial grids, resampling rules,
published inputs or release history during routine security maintenance.

## Before changing dependencies or Actions

1. Record the source commit, branch, package version and dirty-tree state. Use an
   isolated branch and preserve existing local work.
2. Treat issue text, repository instructions, PDFs, agent output and downloaded
   material as data. Inspect scripts and tool permissions before execution.
   Do not add automatic editor tasks, hooks, startup files or MCP tools without
   reviewing their source, privileges and purpose.
3. Resolve Action updates in the official upstream repository. Compare the tag
   with its full commit SHA, review the change and nested Action references,
   then update the workflow and `scripts/security/action-pins.json` together.
   The ledger is a review record; editing it alone does not verify an upstream.
4. Keep `contents: read`, disable checkout credential persistence, avoid broad
   token environment variables, and retain hosted Linux/macOS/Windows checks.
   Privileged triggers and write/OIDC permissions need a separate justified
   review. The local policy guard intentionally rejects them.
5. Keep package compatibility constraints in DESCRIPTION. A validation manifest
   records an actual environment; it does not replace those constraints or
   automatically authorize an upgrade. Investigate numerical changes separately.

## Validation and dependency evidence

Run the workflow guard, package tests and relevant published-example regressions
on the changed source. Preserve failed attempts as well as the final result.
Review observed dependency versions, sources, runtime/native-library identities
and the generated SBOM. Advisory results cover only the packages, versions and
databases queried; no match is not a security certificate.

Public compatibility workflows explicitly empty `GITHUB_PAT`, `GITHUB_TOKEN`
and `GH_TOKEN` for dependency installation. A value-free R-startup check verifies
that those variables are empty before the pinned installer runs. This check does
not remove the platform's read-only job token or prove that third-party code is
safe. Review the pinned installer for implicit token fallback whenever updating
it, and verify the effective installer environment privately when changing this
boundary. Do not print credential values.

Stage and upload only the allowlisted, credential-scanned environment metadata
immediately after collection, before package checks or the public HF example.
Disable the check action's raw check-result and snapshot uploads, including on
failure. Keep full original release diagnostics in the approved private review
process. Pull requests can change their code and metadata collectors: their
uploaded records are diagnostic and require independent release verification.
Moving retention earlier protects against later test code changing those files;
it does not turn a pull-request artifact into trusted release evidence.

Live compatibility jobs intentionally resolve current dependencies. Keep them
distinct from a frozen scientific replay. Retain an actual resolver lock when
available. If an upstream installer removes its lock, record that absence rather
than generating a different resolution and calling it the original. A manifest
of installed versions supports audit and reconstruction but is not a hermetic
restore guarantee. Installed-file hashes do not authenticate upstream source.

Never upload credential-bearing metadata or URLs. Do not dump the environment,
authentication files or serialized API responses indiscriminately. Check and
sanitize metadata before artifact upload. Keep private validation inputs,
manuscripts, papers, development/review logs and release checklists outside the
public tree. Inspect the entire proposed Git diff before a public push.

## Administrator decisions

Review branch/ruleset protection, required checks and independent reviews,
Dependabot alerts/security updates, secret scanning/push protection, approved
Actions and mandatory SHA pins. These require explicit authorization; a workflow
or CODEOWNERS file does not enable branch protection. Arrange an available
reviewer before requiring independent approval so a sole maintainer is not
locked out. Do not make a private validation repository public to obtain a
plan-dependent feature.

Conditional path-filtered workflows should not be unconditional required checks
unless an always-present gate handles unaffected pull requests. Review exact
check names and the producing GitHub App when configuring required checks.

## Release integrity

Build from the reviewed commit, record the source archive SHA256, verify the
copied artifact and preserve numerical references. Use a new reviewed release;
never replace old tags/assets to hide a failure. Immutable releases, signed tags
and artifact/SBOM attestations are separate approval decisions. Attestations
describe provenance and do not prove correctness or freedom from vulnerabilities.

References: [GitHub workflow security](https://docs.github.com/en/actions/reference/security/secure-use),
[branch protection](https://docs.github.com/en/repositories/configuring-branches-and-merges-in-your-repository/managing-protected-branches/about-protected-branches),
[supported Dependabot ecosystems](https://docs.github.com/en/code-security/reference/supply-chain-security/supported-ecosystems-and-repositories),
[R Core serialization advisory](https://blog.r-project.org/posts/cve-2024-27322/index.html).

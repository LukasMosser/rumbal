# Security and sensitive data

Report suspected vulnerabilities privately to the repository owner through an
approved private channel. Include the affected commit, a minimal synthetic
reproducer, the scope of exposure and any workaround. Never attach access
tokens, production decks or customer records. Immediately revoke exposed
credentials at the provider and notify the owner.

Run case files from trusted sources. Native deck includes can read additional
local files. Review changes to workflows, agent configuration and release
scripts as carefully as changes to solver code. Isolate untrusted files and
never run commands copied from an issue in a privileged environment.

This project has no supported production release yet. Security fixes target
the current main branch. Report ordinary solver disagreements through the
numerical issue form with anonymized evidence.

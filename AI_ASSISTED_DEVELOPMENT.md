# AI-assisted development

Recorded as it happened, without inflation or omission.

**Claude Code (Anthropic)** wrote most of the implementation, ran the experiments and
drafted the documentation. The repository owner set the research question, chose the
targets, approved the scope and the compute, and made every judgement about what the
results mean.

| Owner | AI agent |
|---|---|
| Research question and hypothesis | Most implementation code |
| Target selection and experiment design approval | Experiment execution and log collection |
| Final interpretation of results | Analysis scripts and statistical tests |
| Scope limits and compute approval | Documentation drafts |
| Deciding what gets published | Reporting its own errors when found |

## Errors the AI made, and how they surfaced

These are in `docs/CODE_PROVENANCE.md` §3 in full. The honest summary is that the
validation layer caught five implementation errors, and **missed a sixth** — published
figure structures belonging to a different random seed than their label. That one was
found by an external audit comparing sha256 digests, after which sha256, provenance and
label-match gates were added at the publishing step.

Two conclusions this project had already written down were retracted as a result of its
own checks:

1. *"interface pLDDT is a better confidence metric than ipTM"* — the two confidence
   intervals had been compared by eye; bootstrapping the difference put zero inside it.
2. *"DockQ and interaction recovery disagree"* — the measurement had been made on the
   wrong seed's structure.

A third, *"hybrid refinement makes good predictions worse"*, was narrowed from three
targets to one after the two DockQ scales involved were put on a common footing.

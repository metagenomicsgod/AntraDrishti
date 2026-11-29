# AntraDrishti supervised recovery agent

The Recovery Agent reduces avoidable workflow failures without allowing an AI
model to modify a biological analysis autonomously. It is a policy-controlled
layer around the existing Nextflow `-resume` mechanism.

## Permission policy

| Failure class | Behaviour | Permission |
|---|---|---|
| Temporary network or repository outage | Retry from completed Nextflow tasks, at most twice | Automatic |
| Scheduler memory request exceeds available memory | Back up `params.json`, lower only scheduler memory limits, then resume | User approval required |
| Denoising or another scientific-method problem | Explain the likely issue; do not change the method | Expert review required |
| Input/metadata validation, missing databases, checksum problems, software incompatibility, code/output mismatch, unknown failures | Stop and show diagnostic details | Manual correction required |

The agent cannot run arbitrary shell commands, delete data, bypass validation,
substitute a reference database, change taxonomy results, or interpret a result
clinically. Every executed recovery is appended to the run's
`recovery_audit.jsonl`; resource changes also create a numbered backup of
`params.json`.

## Optional AI explanation

The deterministic local policy is always active. External AI explanation is
off by default and never controls execution. To enable it for the Studio process:

```bash
export ANTRADRISHTI_AI_RECOVERY=1
export OPENAI_API_KEY="your-api-key"
export ANTRADRISHTI_AI_MODEL="gpt-5.4-mini"
./studio/start-linux.sh --restart
```

Do not save an API key in this project. Only a bounded log excerpt is used, and
common Windows/Linux paths, email addresses, and long nucleotide sequences are
redacted before a request is sent. Disable external AI by unsetting either
`ANTRADRISHTI_AI_RECOVERY` or `OPENAI_API_KEY` and restarting Studio.

## Limits

No workflow can be guaranteed never to fail: corrupt input, exhausted disk,
unavailable databases, incompatible packages, and invalid experimental designs
can require human correction. The agent's objective is to recover safely when
the resolution is known, and to fail clearly without corrupting scientific
meaning when it is not.

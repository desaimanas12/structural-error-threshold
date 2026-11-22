# Antigravity Research Workstation Guardrails (UM790 Pro)

## 1. Execution & Pipeline Discipline
- **Single-Lane & Data-Before-Prose Gate**: Keep active execution scoped to the current project inside `C:\Research\01_ACTIVE\`. Park tangential project ideas in `C:\Research\00_BACKLOG\`. All data extraction, statistical tests, and figure generation scripts MUST run and pass verification before drafting manuscript prose in `manuscript/paper.qmd`.
- **Zero Synthetic / Mock Data Fallbacks**: Never generate fake, mock, or placeholder biological data if an API call, file read, or schema check fails. Validate live external API schemas and column headers pre-flight, and stop to report the exact error if a real dataset is missing.
- **Subagent Isolation & Concise Logging**: When running `/swarm` or multi-agent tasks, assign each subagent an explicit, non-overlapping read/write subdirectory boundary. Log only concise summary statistics (row counts, p-values, effect sizes, file hashes) to protect the context window.
- **ToS Compliance**: Always run Antigravity as the top-level orchestrator (calling down into local MCP tools if needed); never have external scripts shell out to `agy -p` via consumer OAuth.

## 2. Installed Dual-OS Toolchain & Paths
- **Windows Native CLI**: `uv`, `duckdb`, `quarto` (+ `tinytex`), `typst`, `Rscript`, `git`, and NIH `datasets.exe` / `dataformat.exe` (`$HOME\bin`).
- **WSL 1 Ubuntu Bioconda (`bio` env)**: Invoke Linux genomics tools directly against `/mnt/c/Research/...` via:
  `wsl -d Ubuntu -u manas -- /home/manas/miniforge3/envs/bio/bin/<tool>` (`samtools 1.25`, `bcftools 1.25`, `bedtools v2.31.1`, `fasterq-dump 3.4.1`, `seqkit`).
- **Shared Public Reference Data**: Store reusable GRCh38 references, gnomAD tables, and CZ CELLxGENE `.h5ad` atlases in `C:\Research\99_SHARED_DATA\`.
- **Encrypted Vault Boundary (`V:\`)**: Personal 30x WGS `CRAM`/`VCF` files and private `.env` secrets belong strictly inside the VeraCrypt volume mounted at `V:\` (`C:\Vaults\PrivateVault.hc`), never inside unencrypted `C:\Research\` or cloud-synced `G:\My Drive\`.

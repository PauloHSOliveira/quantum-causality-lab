# GitHub publishing — private repository

**Intended owner:** `PauloHSOliveira`  
**Repository name:** `quantum-causality-lab`  
**Visibility:** `private`  
**Default branch:** `main`

This directory includes an initial local Git commit. It has **not** been uploaded to GitHub yet.

## Option A — one command with GitHub CLI

If `gh` is installed and authenticated on your computer:

```bash
gh repo create PauloHSOliveira/quantum-causality-lab --private --source=. --remote=origin --push
```

The command creates the private repository and pushes `main`. Check the owner and visibility before accepting interactive prompts.

## Option B — create through the GitHub website

1. Visit https://github.com/new
2. Select owner `PauloHSOliveira` and repository name `quantum-causality-lab`.
3. Select **Private**.
4. **Do not** initialize the GitHub repository with README, `.gitignore`, or license; they are already present locally.
5. After creating it, run:

```bash
git remote add origin https://github.com/PauloHSOliveira/quantum-causality-lab.git
git push -u origin main
```

Authenticate with GitHub's supported Git credentials (for example, Git Credential Manager or GitHub CLI); do not place tokens in source files, command history or remote URLs.

## Verify

```bash
git status --short
git remote -v
git log --oneline -1
```

On GitHub, check **Settings → General** to confirm repository visibility is `Private`, and confirm the **Actions** CI check passes.

## Safety

- `.env`, local secrets, virtual environments, Python caches, and runtime outputs are excluded by `.gitignore`.
- `evidence/` contains the curated, non-secret Sprint 0 mathematical evidence and is deliberately versioned.
- No license has been granted. If the project later becomes public, explicitly choose a license before publication.

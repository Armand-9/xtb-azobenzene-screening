# How to publish this project on GitHub — step-by-step

This guide walks you through creating a GitHub repository, setting it up
on your Mac, copying the cleaned pipeline files, and pushing everything.
All commands are run in the **Mac Terminal** unless noted.

---

## Part 1 — One-time setup (if you have never used GitHub from this Mac)

### 1.1  Install Git

Open Terminal and run:

```bash
git --version
```

If Git is not installed, macOS will offer to install Xcode Command Line Tools.
Accept and wait for it to finish.

### 1.2  Configure your identity

```bash
git config --global user.name  "Your Name"
git config --global user.email "you@example.com"
```

### 1.3  Authenticate with GitHub (one-time)

The easiest method is **Personal Access Token (PAT)**:

1. Go to https://github.com/settings/tokens
2. Click **Generate new token (classic)**
3. Give it a name (e.g. "Mac laptop"), tick **repo** scope, and click **Generate token**
4. Copy the token — you will paste it when Git asks for your password

Alternatively, you can set up SSH:

```bash
ssh-keygen -t ed25519 -C "you@example.com"
cat ~/.ssh/id_ed25519.pub   # copy this, then add it on GitHub Settings → SSH keys
```

---

## Part 2 — Create the GitHub repository

1. Go to https://github.com/new
2. Fill in:
   - **Repository name**: `xtb-azobenzene-screening`
   - **Description**: `High-throughput GFN1-xTB/sTDA screening of azobenzene photoswitches for MOST energy storage`
   - **Visibility**: Public
   - **Do NOT** tick "Add README" or "Add .gitignore" — we already have these
3. Click **Create repository**
4. Copy the HTTPS URL shown: `https://github.com/<your-username>/xtb-azobenzene-screening.git`

---

## Part 3 — Set up the local repository on your Mac

### 3.1  Choose a working folder and create the repo

```bash
cd ~/Documents               # or wherever you keep projects
mkdir xtb-azobenzene-screening
cd xtb-azobenzene-screening
git init
```

### 3.2  Copy the cleaned pipeline files into this folder

The files produced by Claude are ready to copy.  Download the archive from
the chat and unzip it, or copy file by file.  The target structure is:

```
xtb-azobenzene-screening/
├── pipeline/
│   ├── settings.py
│   ├── db_utils.py
│   ├── data_preparation.py
│   ├── generate_input.py
│   ├── submit_calculations.py
│   ├── electronic_conf_search.py
│   ├── find_ts.py
│   ├── find_max_abs.py
│   ├── calc_sce.py
│   ├── extract_info.py
│   └── utils.py
├── io_helpers/                  # copy from your existing project
│   ├── io_xtb.py
│   ├── io_gaussian.py
│   ├── io_orca.py
│   └── ...
├── am_15g.xls                   # copy from your existing project
├── environment.yml
├── .gitignore
├── LICENSE
└── README.md
```

### 3.3  Add the tQMC submodule

tQMC is Mads Koerstz's package.  Instead of copying it into your repo, we
link it as a submodule so that the original attribution is preserved and
updates can be pulled in cleanly.

```bash
git submodule add https://github.com/koerstz/QMC tQMC
```

This creates a `tQMC/` folder and a `.gitmodules` file.  Both are committed
to your repo; the actual tQMC code lives in the original repository.

---

## Part 4 — Commit and push

### 4.1  Stage all files

```bash
git add .
```

Check what will be committed (optional but recommended):

```bash
git status
```

Make sure `azobenzenes_purs.csv`, `molecule_data.db`, and any `*.xyz` files
are **not** listed (they should be covered by `.gitignore`).

### 4.2  First commit

```bash
git commit -m "Initial commit: xTB azobenzene MOST screening pipeline

- GFN1-xTB conformer search (electronic_conf_search.py)
- Reaction-path TS search (find_ts.py)
- sTDA absorption + SCE (find_max_abs.py, calc_sce.py)
- SQLite database layer (db_utils.py)
- SLURM submission manager (submit_calculations.py)
- Central settings with generic placeholders (settings.py)
- tQMC added as git submodule
- MIT licence
- conda environment.yml for reproducibility"
```

### 4.3  Connect to GitHub and push

```bash
git remote add origin https://github.com/<your-username>/xtb-azobenzene-screening.git
git branch -M main
git push -u origin main
```

When prompted, enter your GitHub username and paste your PAT as the password.

---

## Part 5 — Verify on GitHub

1. Refresh `https://github.com/<your-username>/xtb-azobenzene-screening`
2. You should see:
   - Your README rendered on the front page
   - The `pipeline/` and `io_helpers/` folders
   - A `tQMC @ <commit hash>` entry (the submodule)
   - No `.db`, `.xyz`, or CSV files

---

## Part 6 — Recommended GitHub extras (do once on the website)

| Setting | Where | Recommended value |
|---|---|---|
| Repository description | Settings → General | copy from README first line |
| Topics / tags | Main page → ⚙ gear icon | `computational-chemistry`, `azobenzene`, `solar-energy`, `xtb`, `most`, `python` |
| Branch protection | Settings → Branches | Protect `main`: require PR before merge |
| License display | Automatic once LICENSE is committed | ✓ |
| Add a citation file | root `/CITATION.cff` | see below |

### Optional: CITATION.cff

Create `CITATION.cff` at the root of the repo so GitHub shows a "Cite this repository" button:

```yaml
cff-version: 1.2.0
title: xTB Azobenzene MOST Screening Pipeline
message: "If you use this software, please cite it as below."
authors:
  - family-names: Bussy
    given-names: Armand
    affiliation: LIED, Université Paris Cité
  - family-names: Perrier-Pineau
    given-names: Aurélie
    affiliation: LIED, Université Paris Cité
repository-code: https://github.com/<your-username>/xtb-azobenzene-screening
license: MIT
date-released: 2025-06-01
```

---

## Part 7 — Keeping the repo up to date from Yoda

When you make changes on the cluster, pull them to your Mac and push:

```bash
# On Yoda: stage and commit your changes
git add pipeline/find_ts.py
git commit -m "fix: improve PATH convergence parameters"
git push

# On Mac: pull the latest
git pull
```

Or, if you prefer to work on Mac and transfer to Yoda:

```bash
# Mac → Yoda via scp
scp pipeline/find_ts.py username@yoda:/home/perrier/ARMAND/WorkFlow_Claude/
```

---

## Quick-reference cheat sheet

```bash
git status                          # see what has changed
git add <file>                      # stage a file
git add .                           # stage everything
git commit -m "your message"        # commit staged changes
git push                            # push to GitHub
git pull                            # fetch + merge from GitHub
git log --oneline -10               # last 10 commits
git diff <file>                     # what changed in a file
git submodule update --remote       # update tQMC to latest upstream
```

# Git cheatsheet — CF-Genesis-Helios-Project

A practical guide for working with this repository on your **laptop** and on **Gemini** (the HPC
cluster). No prior git experience assumed. Repo:
`https://github.com/ogarcia-lab/CF-Genesis-Helios-Project`

---

## 1. The mental model (read this once)

Git tracks the history of a folder of files. GitHub is a website that hosts a shared copy of that
history so several people (and several machines) can sync to it.

- **Repository ("repo")** — the project folder, plus its full history of changes.
- **Remote** — the shared copy on GitHub. Ours is named `origin`.
- **Clone** — make a local copy of the repo on a machine (you do this once per machine).
- **Commit** — a saved snapshot of your changes, with a message describing them. Local only until
  you push.
- **Push** — upload your commits to GitHub so others can see them.
- **Pull** — download other people's commits from GitHub into your local copy.
- **Branch** — a parallel line of work. The default branch here is `main`.

The everyday loop is: **pull → edit → commit → push.** Pull before you start, push when you pause.

```
   your laptop  ──push──▶  GitHub (origin)  ◀──push──  Gemini
        ▲                    │      ▲                    │
        └───────pull─────────┘      └───────pull─────────┘
```

GitHub is the hub. Your laptop and Gemini never talk to each other directly — they sync *through*
GitHub.

---

## 2. One-time setup on a machine

Do this once on your laptop, and once on Gemini.

```bash
# tell git who you are (shows up on your commits)
git config --global user.name  "Olivia Garcia"
git config --global user.email "you@example.com"   # use your GitHub email
```

### Logging in to GitHub

GitHub will not accept your account password over the command line — you need either the GitHub
CLI or a Personal Access Token (PAT).

**Easiest (laptop): GitHub CLI**
```bash
# install gh first (https://cli.github.com), then:
gh auth login          # choose GitHub.com → HTTPS → login with browser
```
This stores your credentials so `git pull`/`git push` just work.

**On Gemini (or anywhere without a browser): Personal Access Token**
1. On GitHub: **Settings → Developer settings → Personal access tokens → Tokens (classic) →
   Generate new token**. Tick the **`repo`** scope. Copy the token (you only see it once).
2. The first time you `git push`, git asks for a username and password. Enter your GitHub
   username, and **paste the token as the password.**
3. Cache it so you are not asked every time:
   ```bash
   git config --global credential.helper store   # saves to ~/.git-credentials (plain text)
   ```
   On a shared cluster, prefer `cache` with a timeout instead of `store`:
   ```bash
   git config --global credential.helper 'cache --timeout=3600'
   ```

---

## 3. Getting the repo onto a machine (clone)

Do this once per machine, in the directory where you keep projects.

```bash
cd ~/projects                      # or wherever you want it to live
git clone https://github.com/ogarcia-lab/CF-Genesis-Helios-Project.git
cd CF-Genesis-Helios-Project
```

You now have the whole project and its history. On **Gemini**, do the exact same thing after
`ssh`-ing in — clone into your workspace, **not** into a `/tgen_labs` data directory.

---

## 4. The everyday workflow

```bash
# 1. start by getting the latest from GitHub
git pull

# 2. ... do your work: edit files, add scripts, update the manuscript ...

# 3. see what changed
git status                 # which files are modified/new
git diff                   # exact line-by-line changes (q to quit)

# 4. stage the changes you want to save
git add path/to/file       # one file
git add .                  # everything that changed in this folder & below

# 5. commit them with a clear message
git commit -m "Add hotspot residue analysis for 8VDL"

# 6. send them to GitHub
git push
```

**Commit messages:** one short line saying what you did ("Add EPCR contact figure", "Fix epitope
residue numbering"). Present tense, specific. They become the project's history.

**How often:** commit small, logical chunks often; push whenever you want others (or your other
machine) to see your work or to back it up.

---

## 5. Working on two machines (laptop ↔ Gemini)

This is the common pattern: write/analyze on your laptop, run heavy jobs on Gemini.

- **Before editing on either machine:** `git pull` first, so you start from the latest.
- **After finishing on either machine:** `commit` and `push`, so the other machine can pull it.
- Treat GitHub as the single source of truth. If you always pull-before and push-after, the two
  machines stay in sync and you avoid conflicts.

---

## 6. What does NOT go in git

This repo is for **code, scripts, the manuscript, small inputs, and notes** — things that are small
and worth versioning. It is **not** for large data.

- Big outputs (PDB/CIF ensembles, parquet, trajectories, AlphaFold outputs) live on **`/tgen_labs`**
  on Gemini and are deliberately ignored by git (see `.gitignore`). Never `git add` them.
- If `git status` shows a huge file you did not expect, stop and ask — don't commit it. Once a big
  file is pushed, it's painful to remove from history.

Rule of thumb: if you could regenerate it by running a script, it probably doesn't belong in git —
the *script* does.

---

## 7. Branches (optional, once you're comfortable)

For experiments you're not sure about, work on a branch instead of `main`:

```bash
git checkout -b my-experiment    # create and switch to a new branch
# ... edit, add, commit as usual ...
git push -u origin my-experiment # publish the branch to GitHub
```
On GitHub you can then open a **Pull Request** to merge it into `main` after review. To get back to
the main line: `git checkout main`.

---

## 8. When something looks wrong

```bash
git status                 # almost always the first thing to run — it tells you the state
git log --oneline -10      # recent history (q to quit)
git pull                   # "updates were rejected" on push usually means: pull first, then push
```

- **"Your local changes would be overwritten by merge"** — you have uncommitted edits. Commit them
  (`git add` + `git commit`) or stash them (`git stash`), then `git pull`.
- **Merge conflict** (two people edited the same lines) — git marks the spots in the file with
  `<<<<<<<`, `=======`, `>>>>>>>`. Edit the file to the version you want, delete those markers,
  then `git add` the file and `git commit`. Ask if unsure — conflicts are normal and fixable.
- **Accidentally committed a big file** — don't push; ask for help removing it before it spreads.

When in doubt: run `git status`, and don't force anything (`--force` / `-f`) unless someone who
knows the repo tells you to. Force-push can erase other people's work.

---

## 9. Quick reference

| I want to… | Command |
|---|---|
| Copy the repo to this machine | `git clone https://github.com/ogarcia-lab/CF-Genesis-Helios-Project.git` |
| Get the latest changes | `git pull` |
| See what I changed | `git status` then `git diff` |
| Save my changes locally | `git add .` then `git commit -m "message"` |
| Upload my changes | `git push` |
| See recent history | `git log --oneline` |
| Make a new branch | `git checkout -b branch-name` |
| Switch back to main | `git checkout main` |

Build the project's living lab-notebook PDF (after `cd manuscript`): `tectonic main.tex` → `main.pdf`.

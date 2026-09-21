# Repository access and updates

Public repository: [Elliott0114/crc-hlaii-macrophages](https://github.com/Elliott0114/crc-hlaii-macrophages).

```bash
git clone https://github.com/Elliott0114/crc-hlaii-macrophages.git
cd crc-hlaii-macrophages
sha256sum -c PUBLIC_FILES.sha256
```

Follow the README to create the environment, obtain inputs and run the analyses. Keep downloaded data, generated results, private path maps and local acceptance records outside the repository.

For updates, review `git diff` and stage the intended code or documentation files explicitly. Refresh `PUBLIC_FILES.sha256` when tracked files change. Check `git diff --cached --name-only` before committing; it must contain no source matrices, spreadsheets, generated figures, credentials or local research history. A versioned GitHub release and archival DOI can identify a future publication snapshot.

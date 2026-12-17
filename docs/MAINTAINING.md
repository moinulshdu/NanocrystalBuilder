# Publishing a new version

1. Copy the new app files into this repository folder (keep `.git`, `.gitignore`, `.gitattributes`, `docs/`).
2. In GitHub Desktop, write a summary such as `Nanocrystal Builder 1.4` and click **Commit**, then **Push origin**.
3. On github.com open **Releases › Draft a new release**, create a new tag (for example `v1.4.0`), use the title `Nanocrystal Builder 1.4`, paste the CHANGELOG entry, and attach the new `NanocrystalBuilder.zip` (do not unzip it).
4. The website's Download button points to the latest release, and its counter adds up the downloads of all releases.

Screenshots for the README live in `docs/screenshots/`. Replace a picture by saving a new one with the same file name.

## Web app (version 2.0)

- The web app is the folder web/. The workflow .github/workflows/pages.yml publishes it on GitHub Pages at https://moinulshdu.github.io/NanocrystalBuilder/ each time web/ changes on main. One-time setup on github.com: Settings › Pages › Source: GitHub Actions.
- After changing the Python data, CIF files or the manual, run `python tests/web/make_web_data.py` (rewrites web/js/data.js and web/js/help.js), then `python tests/web/make_golden.py` and `node tests/web/check_golden.mjs` to confirm both apps still give the same atoms.
- When you change any web file, raise the CACHE name in web/sw.js (for example ncb-2.0.2) so phones pick up the new version.

# Publishing the RWDID Web Calculator

1. Download and extract the website package.
2. Upload the contents of the extracted folder to the root of the `RWDID-website` repository. Do not upload the enclosing folder as a nested directory.
3. Preserve the repository's existing `.github/workflows/pages.yml` file and other repository-specific settings.
4. Commit the updated files to the `main` branch.
5. Wait for the `pages build and deployment` workflow to complete successfully.
6. Open the published site and hard-refresh the browser. Confirm the header displays the current build identifier.
7. Check the Calculator, Methods, Analysis code, and Input guide pages. Run the synthetic scoring tests locally before publishing when making further code changes.

The repository uses GitHub Pages with the `main` branch and repository root as the publishing source.

#!/usr/bin/env bash
set -euo pipefail

version=$(awk '$1 == "Version:" {print $2}' DESCRIPTION)
tag="v$version"
case "$GITHUB_REF" in
    refs/heads/main) [[ "$version" == 0.9.0 ]] || exit 0 ;;
    "refs/tags/$tag") ;;
    *) echo "Release ref $GITHUB_REF does not match package version $version" >&2; exit 1 ;;
esac

asset="rkalos_${version}_R-4.5.3_ubuntu-24.04_amd64.tar.gz"
archive="$1/$asset"
test -s "$archive"
commit=$(git rev-parse HEAD)
if [[ "$version" == 0.9.0 ]]; then
    git merge-base --is-ancestor "$commit" origin/main
fi

# Later main builds at the same package version keep the original release.
release=$(gh api --paginate 'repos/{owner}/{repo}/releases?per_page=100' |
    jq -cs --arg tag "$tag" '.[][] | select(.tag_name == $tag)')
draft=false
uploaded=false
if [[ -n "$release" ]]; then
    draft=$(jq -r .draft <<<"$release")
    uploaded=$(jq --arg name "$asset" 'any(.assets[]; .name == $name and .state == "uploaded")' <<<"$release")
fi
if [[ "$uploaded" == true && "$draft" == false ]]; then
    echo "$asset is already published on $tag."
    exit 0
fi

tag_commit=$(git rev-parse --verify --quiet "refs/tags/$tag^{commit}") || tag_commit=''
if [[ -n "$tag_commit" && "$tag_commit" != "$commit" ]]; then
    echo "$tag points to $tag_commit, but the verified binary was built from $commit." >&2
    exit 1
fi
marker="<!-- rkalos-ubuntu-binary:$commit -->"
if [[ -n "$release" ]]; then
    if [[ -z "$tag_commit" && $(jq -r .target_commitish <<<"$release") != "$commit" ]]; then
        echo "Cannot verify the commit of the existing release $tag." >&2
        exit 1
    fi
    if [[ "$draft" == true ]]; then
        # gh can leave its draft (including a partial asset) on an interrupted upload.
        if [[ $(jq -r .body <<<"$release") != *"$marker"* ]]; then
            echo "A separate draft already exists for $tag." >&2
            exit 1
        fi
        gh release upload "$tag" "$archive" --clobber
        gh release edit "$tag" --draft=false
    elif jq -e --arg name "$asset" 'any(.assets[]; .name == $name and .state == "starter")' <<<"$release" >/dev/null; then
        # GitHub can retain an empty asset when an upload to an existing release fails.
        gh release upload "$tag" "$archive" --clobber
    else
        gh release upload "$tag" "$archive"
    fi
else
    gh release create "$tag" "$archive" --target "$commit" --title "rkalos $version" \
        --notes "Ubuntu 24.04 (amd64) binary for R 4.5.3. Install Rcpp and the Ubuntu runtime packages \`libopenblas0-pthread\`, \`liblapacke\`, and \`libgomp1\`, then run \`R CMD INSTALL $asset\`.

$marker"
fi

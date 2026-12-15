#!/usr/bin/env bash
#
# get_hilapp.sh - download a prebuilt, statically linked hilapp binary matching this
# hila source tree, and install it to hilapp/bin/hilapp, and the clang builtin headers it
# needs to hilapp/include.
#
# Binaries are built by the GitHub workflow .github/workflows/hilapp-binaries.yml for
# Linux x86_64 and aarch64, for each change of hilapp/ on the main branch, and kept in the
# release "hilapp-binaries".  A binary is identified by  hilapp-s<signature>-<tree>, where
# <signature> is HILA_SIGNATURE_NUMBER and <tree> the git tree hash of the hilapp/
# directory.  Thus the binary corresponds exactly to the checked-out hilapp source.
#
# Usage:  hilapp/get_hilapp.sh [options]
#   -c, --compatible   if there is no binary for this exact source version, use the newest
#                      binary with the same signature number
#   -f, --force        download even if the installed binary is already this version
#   -r, --repo <o/r>   GitHub repository (default CFT-HY/HILA, or $HILAPP_REPO)
#   -h, --help         this help
#
# For testing, the download location can be changed with $HILAPP_DOWNLOAD_URL (default
# https://github.com/<repo>/releases/download/hilapp-binaries).
#
# Needs git, curl or wget, tar and sha256sum (or shasum).  After "git pull" run this again;
# it does nothing if the binary is up to date.  The installed files get the same group
# access rights as the user has (chmod g=u), for directories shared by a group.

set -euo pipefail

repo="${HILAPP_REPO:-CFT-HY/HILA}"
compatible=0
force=0

usage() {
    sed -n '3,/^$/s/^# \{0,1\}//p' "$0"
    exit "${1:-0}"
}

while [ $# -gt 0 ]; do
    case "$1" in
    -c | --compatible) compatible=1 ;;
    -f | --force) force=1 ;;
    -r | --repo)
        shift
        repo="${1:?--repo needs owner/name}"
        ;;
    -h | --help) usage 0 ;;
    *)
        echo "get_hilapp.sh: unknown option '$1'" >&2
        usage 1
        ;;
    esac
    shift
done

error() {
    echo "get_hilapp.sh: ERROR: $*" >&2
    exit 1
}

hilapp_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
hila_dir="$(dirname "${hilapp_dir}")"
bin_dir="${hilapp_dir}/bin"

# architecture
case "$(uname -s)-$(uname -m)" in
Linux-x86_64 | Linux-amd64) arch=x86_64 ;;
Linux-aarch64 | Linux-arm64) arch=aarch64 ;;
*) error "no prebuilt hilapp for $(uname -s) $(uname -m), build it from source (see hilapp/Makefile)" ;;
esac

# source version: signature number and git tree hash of hilapp/
sig=$(awk '/^#define HILA_SIGNATURE_NUMBER/ {print $3}' "${hila_dir}/libraries/hila_signatures.h")
[ -n "${sig}" ] || error "could not read HILA_SIGNATURE_NUMBER from libraries/hila_signatures.h"

command -v git > /dev/null || error "git is needed to identify the hilapp source version"
tree=$(git -C "${hila_dir}" rev-parse --short=12 HEAD:hilapp 2> /dev/null) ||
    error "could not get the git version of ${hilapp_dir} (not a git checkout?)"

version="hilapp-s${sig}-${tree}"

if ! git -C "${hila_dir}" diff --quiet HEAD -- hilapp/src hilapp/Makefile libraries/hila_signatures.h; then
    echo "get_hilapp.sh: WARNING: hilapp/src has local changes, which are not in the prebuilt binary" >&2
fi

# downloader
if command -v curl > /dev/null; then
    fetch() { curl -fsSL --retry 3 -o "$2" "$1"; }
    fetch_stdout() { curl -fsSL --retry 3 "$1"; }
elif command -v wget > /dev/null; then
    fetch() { wget -q -O "$2" "$1"; }
    fetch_stdout() { wget -q -O - "$1"; }
else
    error "curl or wget is needed"
fi

if command -v sha256sum > /dev/null; then
    sha_check() { sha256sum -c --status "$1"; }
elif command -v shasum > /dev/null; then
    sha_check() { shasum -a 256 -c --status "$1"; }
else
    error "sha256sum or shasum is needed"
fi

download_url="${HILAPP_DOWNLOAD_URL:-https://github.com/${repo}/releases/download/hilapp-binaries}"

release_file="${bin_dir}/.hilapp_release"

tmp=$(mktemp -d)
trap 'rm -rf "${tmp}"' EXIT

download() {
    # $1 = version; returns non-zero if the binary does not exist
    asset="$1-linux-${arch}.tar.gz"
    local url="${download_url}/${asset}"
    fetch "${url}" "${tmp}/${asset}" 2> /dev/null && fetch "${url}.sha256" "${tmp}/${asset}.sha256"
}

up_to_date() {
    # $1 = version
    [ "${force}" = 0 ] && [ -x "${bin_dir}/hilapp" ] && [ -f "${release_file}" ] &&
        [ "$(cat "${release_file}")" = "$1" ]
}

if up_to_date "${version}"; then
    echo "hilapp is up to date (${version})"
    exit 0
fi

echo "Downloading ${version} for linux-${arch} from ${download_url}"

if ! download "${version}"; then
    if [ "${compatible}" = 0 ]; then
        cat >&2 << EOF
get_hilapp.sh: no prebuilt hilapp for this source version (${version}).
  Binaries are built for the main branch of ${repo}; this checkout may be on another
  branch, have unpushed commits, or the build may not have finished yet.  Options:
    hilapp/get_hilapp.sh --compatible    newest binary with the same signature ${sig}
    make -C hilapp install               build from source (needs llvm/clang development files)
EOF
        exit 1
    fi

    # newest binary with the same signature
    compat=$(fetch_stdout "${download_url}/hilapp-s${sig}-latest.txt" 2> /dev/null | head -1) || true
    case "${compat}" in
    hilapp-s"${sig}"-*) ;;
    *) error "no prebuilt hilapp with signature ${sig} found" ;;
    esac
    if up_to_date "${compat}"; then
        echo "hilapp is up to date with the newest compatible binary (${compat})"
        exit 0
    fi
    echo "get_hilapp.sh: WARNING: using ${compat}, which is not built from exactly this hilapp source" >&2
    download "${compat}" || error "download of ${compat} failed"
    version="${compat}"
fi

(cd "${tmp}" && sha_check "${asset}.sha256") || error "checksum of ${asset} does not match"

mkdir -p "${tmp}/x"
tar -C "${tmp}/x" -xzf "${tmp}/${asset}"
"${tmp}/x/hilapp" --help > /dev/null 2>&1 || error "downloaded hilapp does not run on this system"

mkdir -p "${bin_dir}"
if [ -e "${bin_dir}/hilapp" ]; then
    mv -f "${bin_dir}/hilapp" "${bin_dir}/hilapp.previous"
fi
mv "${tmp}/x/hilapp" "${bin_dir}/hilapp"
# tar keeps the build time of the release, set the install time instead: applications
# depend on the hilapp binary (libraries/main.mk) and must be recompiled with it
touch "${bin_dir}/hilapp"

# clang builtin headers (stddef.h etc.) of the binary, hilapp finds them in hilapp/include
if [ -d "${tmp}/x/include" ]; then
    rm -rf "${hilapp_dir}/include"
    mv "${tmp}/x/include" "${hilapp_dir}/include"
fi
echo "${version}" > "${release_file}"

# on shared (e.g. project) directories the whole group maintains hila: give the group the
# same access rights as the user, so that others in the group can update hilapp too
chmod g=u "${bin_dir}/hilapp" "${release_file}"
[ -d "${hilapp_dir}/include" ] && chmod -R g=u "${hilapp_dir}/include"

echo "Installed ${bin_dir}/hilapp (${version})"
sed 's/^/    /' "${tmp}/x/BUILD_INFO"

#!/usr/bin/env bash
set -euo pipefail

# Build the modern HTSlib used by TargetDepth and grapes_sv2. Set
# GRAPES_HTSLIB_ONLY=1 to build just the dependency (e.g. in the SV image build).
# The release archive includes htscodecs.
script_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
htslib_version=1.25
htslib_sha256=158c271e4e2986bb2dd11283b640edc10c56695b293df77a109ce99480303730
dependency_dir="$script_dir/.build/deps"
archive="$dependency_dir/htslib-$htslib_version.tar.bz2"
source_dir="$dependency_dir/htslib-$htslib_version"
install_prefix="$script_dir/.build/htslib-$htslib_version"
build_jobs=${TARGETDEPTH_BUILD_JOBS:-2}

for program in curl sha256sum tar make pkg-config; do
    command -v "$program" >/dev/null || { echo "Missing build dependency: $program" >&2; exit 1; }
done

if [[ ! -f "$install_prefix/lib/pkgconfig/htslib.pc" || ! -f "$install_prefix/lib/libhts.a" ]]; then
    mkdir -p "$dependency_dir"
    if [[ ! -f "$archive" ]]; then
        curl --fail --location --retry 3 \
            "https://github.com/samtools/htslib/releases/download/$htslib_version/htslib-$htslib_version.tar.bz2" \
            --output "$archive.tmp"
        mv "$archive.tmp" "$archive"
    fi
    printf '%s  %s\n' "$htslib_sha256" "$archive" | sha256sum --check
    if [[ ! -f "$source_dir/configure" ]]; then
        tar -xjf "$archive" -C "$dependency_dir"
    fi
    (
        cd "$source_dir"
        ./configure --prefix="$install_prefix" --with-libdeflate \
            --disable-libcurl --disable-plugins
        make -j "$build_jobs" libhts.a
        make -j "$build_jobs" install
    )
fi

if [[ ${GRAPES_HTSLIB_ONLY:-0} == 1 ]]; then
    exit 0
fi

make -C "$script_dir" HTSLIB_PREFIX="$install_prefix" all
build_information=$("$script_dir/TargetDepth" --version)
printf '%s\n' "$build_information"
if [[ "$build_information" != *"libdeflate: yes"* ]]; then
    echo "The private HTSlib build must include libdeflate support." >&2
    exit 1
fi

#!/usr/bin/env bash
# SPDX-FileCopyrightText: © 2026 PRISMS Center at the University of Michigan
# SPDX-License-Identifier: GNU Lesser General Public Version 2.1
#
# This script uses clang-format on files.
#
# It prefers a matching version of clang-format in PATH over the one that
# pre-commit would pip install into its venv. This is necessary for
# Nix-based systems.
#
# Usage behavior is the same as clang-format.
#
# Usage:
# ./clang_format_hook.sh [files...]
#

# Strict mode
set -euo pipefail

CLANG_FORMAT_VERSION=18

find_system_clang_format() {
  local IFS=:
  # Loop over path entries (colon separated)
  for dir in $PATH; do
    # Skip pre-commit cache directories
    case "$dir" in
    */.cache/pre-commit/*) continue ;;
    esac
    # Check for clang-format and clang-format-# to see if they match
    for candidate in "clang-format-${CLANG_FORMAT_VERSION}" clang-format; do
      if [ -x "${dir}/${candidate}" ] &&
        "${dir}/${candidate}" --version 2>/dev/null | grep -q "version ${CLANG_FORMAT_VERSION}\."; then
        printf '%s\n' "${dir}/${candidate}"
        return 0
      fi
    done
  done
  return 1
}

# Found clang-format
if system_clang_format=$(find_system_clang_format); then
  exec "${system_clang_format}" "$@"
fi

# Fallback
exec clang-format "$@"

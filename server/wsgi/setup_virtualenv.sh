#!/bin/bash

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" >/dev/null 2>&1 && pwd)"
# PANAV is panav_rs, its Rust port, in the submodule bmrbapi/submodules/panav_rs, installed below.
#  Building it needs cargo
git -C "${SCRIPT_DIR}" submodule update --init bmrbapi/submodules/panav_rs || exit 1
if [[ ! -d "${SCRIPT_DIR}/venv" ]]; then
  python3 -m venv ${SCRIPT_DIR}/venv
  source "${SCRIPT_DIR}"/venv/bin/activate
  pip3 install --upgrade pip
  pip3 install -r ${SCRIPT_DIR}/requirements.txt
  pip3 install "${SCRIPT_DIR}"/bmrbapi/submodules/panav_rs
else
  source "${SCRIPT_DIR}"/venv/bin/activate
  pip3 install --upgrade pip --quiet
  pip3 install -r ${SCRIPT_DIR}/requirements.txt --quiet
  pip3 install "${SCRIPT_DIR}"/bmrbapi/submodules/panav_rs --quiet
fi

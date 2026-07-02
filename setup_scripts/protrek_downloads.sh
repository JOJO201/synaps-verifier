#!/usr/bin/env bash
set -euo pipefail

download_repo() {
    local repo_id="$1"
    local repo_type="$2"
    local local_dir="$3"

    local api_url base_url
    case "$repo_type" in
        model)
            api_url="https://huggingface.co/api/models/$repo_id"
            base_url="https://huggingface.co/$repo_id/resolve/main"
            ;;
        dataset)
            api_url="https://huggingface.co/api/datasets/$repo_id"
            base_url="https://huggingface.co/datasets/$repo_id/resolve/main"
            ;;
        *)
            echo "Unsupported repo_type: $repo_type" >&2
            exit 1
            ;;
    esac

    mkdir -p "$local_dir"

    curl -fsSL "$api_url" \
    | jq -r '.siblings[].rfilename' \
    | while IFS= read -r file; do
        mkdir -p "$local_dir/$(dirname "$file")"
        wget -q --show-progress -O "$local_dir/$file" "$base_url/$file"
    done
}

download_repo "westlake-repl/faiss_index"  "dataset" "model_weights/protrek/faiss_index"
download_repo "westlake-repl/ProTrek_35M"  "model"   "model_weights/protrek/weights/ProTrek_35M"
download_repo "westlake-repl/ProTrek_650M" "model"   "model_weights/protrek/weights/ProTrek_650M"

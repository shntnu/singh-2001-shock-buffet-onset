---
name: remote-session-context
description: >-
  Avoid silent context loss and API quota failures when gathering context across isolated
  remote VMs, @-mentioned conversations, long GitHub threads, and Google Drive folders.
  Use when inspecting @conversation mentions, reading multi-comment gh issue/pr threads,
  or listing and batch-downloading files with gdrive.
---

# Remote Session Context & Handoffs

1. **Google Drive rate limits (`gdrive`):** Recursive `gdrive readonly tree` and parallel downloads can fail with `403 rateLimitExceeded`. Prefer `gdrive readonly ls <folder_id> --json` per folder, and run batch downloads/uploads sequentially with brief pacing (`~0.5s`) and exponential backoff on `403`.
2. **`@conversation` transcript availability:** Remote VMs only mount `@conversation` transcripts under `/home/antigravity/.gemini/jetski/scratch/mentioned_conversations/` when the referenced VM is awake. Check what is actually mounted first; if a referenced session is missing, say so upfront before falling back to GitHub threads, repo docs, or Drive logs.
3. **Long GitHub threads (`gh`):** Tool stdout buffers (~8 KB) truncate long `gh issue view` / `gh pr view` outputs from the top, cutting off opening instructions. Redirect long threads to a scratch/gitignored file and read from line 1.

# Round 4 release request — Airlock text

Plain-text content to paste into the Airlock release request for the Round 4
outputs (108 moderately_sensitive files across 12 actions).

Airlock organises files into **file groups**, and each group has a **context**
field and a **controls** field. (See
https://docs.opensafely.org/using-opensafely/viewing-and-releasing-outputs/viewing-and-releasing-with-airlock/)

## Files here

- `context.txt` — paste into the file group **context** field. Contains the
  study background, the 2017-06 to 2025-06 analytic-window change, the
  regression population-size / degrees-of-freedom statement, and a one-line
  description of every one of the 108 released files.
- `controls.txt` — paste into the file group **controls** field. Contains the
  statistical disclosure controls (round-5 / redact-1-7, sparse-row
  suppression, server-side term-level counts, ITS / mediation specifics, and
  secondary-disclosure checks).

## How to use

- **Simplest:** put all 108 files in a single file group, paste `context.txt`
  into its context field and `controls.txt` into its controls field.
- **By action:** if you split the files into one group per action, copy the
  relevant action paragraph(s) from `context.txt` into each group's context
  field, and paste the whole `controls.txt` into each group's controls field
  (the controls apply to all groups).

## Getting the text into the Level 4 environment

If the Level 4 RDP allows client-to-server paste, copy from these files on your
local machine and paste into Airlock. If the clipboard is disabled, `git pull`
this repo inside the Level 4 environment and copy from these files there.

These files contain only output descriptions and SDC statements — no patient
data — so they are safe to keep in the (public) study repository.

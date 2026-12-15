# One-way mirror to the MASTER GitLab

Decision (Danilo, 2026-12-15, "T6"): GitHub is the working repository; the code is
mirrored **one way** to the lab's GitLab at MASTER/IAG-USP. Nobody commits on the
GitLab copy.

## Options, without storing a secret in this repository

1. **Pull mirroring configured on GitLab** (GitLab fetches from the public GitHub URL).
   No credential needed when this repository is public. Availability depends on the
   GitLab edition/plan of the lab instance.
2. **Scheduled job on a lab machine** (e.g. a cron on Swell) running `git fetch` from
   GitHub and `git push --mirror` to GitLab with a GitLab deploy token stored only on
   that machine.

Status: pending — needs a project in the lab's GitLab group (Danilo/IT).

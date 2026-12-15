# Changelog

All notable changes to this repository are listed here, newest first.

> **Release notes for versions after v0.2.0 are in [NEWS.md](NEWS.md)**, which [release-please](https://github.com/googleapis/release-please) writes automatically from commit messages. This file keeps the history through v0.2.0.

Base URL for commits: `https://github.com/noahlorinczcomi/gent/commit/<hash>`

---

## 2026-12-14 — v0.2.0

> **Default P-values from `gent()` have changed.** `gent()` and the functions that call it, such as `gent_genomewide()` and `wgent_genomewide()`, now compute P-values with the saddlepoint approximation instead of the Gamma approximation. The Gamma approximation overstated significance in the tail, often by orders of magnitude, so small P-values from earlier versions will generally become larger. Pass `method = "gamma"` to reproduce earlier results.

- chore: release v0.2.0 (`DESCRIPTION` and `cli/pixi.toml` → `0.2.0`)
- feat: Saddlepoint approximation of P-values (#26) (new `method = c("saddlepoint", "gamma")` in `gent()`, defaulting to saddlepoint; any symmetric `A` works, including indefinite; a non-symmetric `A` is replaced by its symmetric part, fixing the Gamma variance; `A` is documented as `zs' A zs`; single-SNP genes work in `gent(..., xqtl_Z = )` and `wgent_genomewide()`) — [`1404bb9`](https://github.com/noahlorinczcomi/gent/commit/1404bb991dd4727640002c19b5f6f94374ae9044)

## 2026-12-10 — v0.1.2

> **Upgrade if you use `mugent_genomewide()`, `wgent_genomewide()` or `pixi run gent --test mugent`.** In v0.1.0 and v0.1.1 (and since 2025-10-18), `mugent_genomewide()` silently returned empty results, and `wgent_genomewide()` did the same with its default `verbose = TRUE`. Results from those versions should be re-run. `gent_genomewide()` and the single-gene functions (`gent()`, `mugent()`, `mugent_ph()`, `mugent_pleio()`) were not affected.

- chore: release v0.1.2 (`DESCRIPTION` and `cli/pixi.toml` → `0.1.2`)
- fix: repair genome-wide MuGenT/wGenT and clean up the CLI (#23) (`mugent_genomewide()`/`wgent_genomewide()` no longer skip every gene; `wgent_genomewide()` uses the right chromosome; `*_genomewide()` restore the working directory; the CLI loads the package via `pkgload`, adds `--quiet`, and `fetch-ld` resumes interrupted downloads; removed `LD.fetch`) — [`c5f9a17`](https://github.com/noahlorinczcomi/gent/commit/c5f9a175244edd04e2146d844890f6380addbf0b)

## 2026-12-10 — v0.1.1

- chore: release v0.1.1 (`Version: 0.1` → `0.1.1` in `DESCRIPTION`)
- ci: add R CMD check workflow and README badge (#21) — [`900544e`](https://github.com/noahlorinczcomi/gent/commit/900544eeab6578dde4c7937c583735f37ab60277)
- fix: pass R CMD check and repair ld() (#20) (`NAMESPACE` now imports dplyr/ggplot2, so `%>%` works without attaching dplyr; `ld()` works again and no longer changes the working directory or deletes unrelated files) — [`40b8ff7`](https://github.com/noahlorinczcomi/gent/commit/40b8ff7a6e3a049f2b1d6215822f1842c7a40b22)

## 2026-07-01

- docs: README decoration (#19) — [`850c1fc`](https://github.com/noahlorinczcomi/gent/commit/850c1fca74969c28b59965511970dff003c58096)

## 2026-06-16 — v0.1.0

- feat: verbose cli with new window size default (#18) — [`c63487e`](https://github.com/noahlorinczcomi/gent/commit/c63487eae1d6bc2b629da433a36b14f3a8c988f0)

## 2026-05-23

- chore: cleaning deprecated files (#17) — [`0436f44`](https://github.com/noahlorinczcomi/gent/commit/0436f44424c9bd05b9a45864debb0c91afcb2b58)

## 2026-05-17

- docs: clean tl;dr — [`9f36f76`](https://github.com/noahlorinczcomi/gent/commit/9f36f76128d36eb0e3dd365cb7ec200d31ea5718) · [`66170ef`](https://github.com/noahlorinczcomi/gent/commit/66170ef2b821f11217967bc305da2b3e1c522233)
- docs: add tl;dr — [`2e9f8d2`](https://github.com/noahlorinczcomi/gent/commit/2e9f8d200da0944cbde1d808481a0a2822fbda34)
- docs: update publication — [`9082199`](https://github.com/noahlorinczcomi/gent/commit/908219986357db36d053e4096256549246a62337)
- feat: Cli (#16) — [`9b97888`](https://github.com/noahlorinczcomi/gent/commit/9b978883be95d0504ed06be0fd4b66263ba7bb4f)

## 2026-05-15

- chore: ignore files — [`5bb9ef4`](https://github.com/noahlorinczcomi/gent/commit/5bb9ef4accf79725755dfb027ed28b4457cc89ce)
- feat: allow adjusting SuSiE L (#15) — [`050f918`](https://github.com/noahlorinczcomi/gent/commit/050f918dddffe5b9e535e05b33d948959677989f)

## 2026-04-28

- feat: GenT CLI with R (#14) — [`e291483`](https://github.com/noahlorinczcomi/gent/commit/e2914831458bbdf9fd684f92bc845fe58ef416ca)

## 2026-04-25

- fix: remove CI/CD workflow — [`64c5d41`](https://github.com/noahlorinczcomi/gent/commit/64c5d41a05430151f412e1ed6156e8f10c08b90f)
- fix: CI/CD — [`b5ee68d`](https://github.com/noahlorinczcomi/gent/commit/b5ee68d28ecdea2bf52ca60a965f1629a56b81a8)
- chore: code owner — [`43e921b`](https://github.com/noahlorinczcomi/gent/commit/43e921b39873d428469fef3b79d14a95c9f6723a)
- fix: remove renv.lock from CI, simplify workflow — [`94d0702`](https://github.com/noahlorinczcomi/gent/commit/94d07028ae8e299d828a9df9cbc24e31610d6d7b)

## 2026-04-24

- feat: add CI/CD — [`ff676bd`](https://github.com/noahlorinczcomi/gent/commit/ff676bdc15ef169562913e8e423ce7a2244fef8d)
- chore: clean repo + .gitignore edits — [`992e36a`](https://github.com/noahlorinczcomi/gent/commit/992e36af60f19f3e4cebf74947908a664d255e6b)
- fix: CI/CD (multiple iterations) — [`73dab2a`](https://github.com/noahlorinczcomi/gent/commit/73dab2a0f7b3a53fa62542b185b993c496f9fa4e) · [`b7b0a43`](https://github.com/noahlorinczcomi/gent/commit/b7b0a43a80ac00e0e106c4ad0e29fecbeba22175) · [`43520a0`](https://github.com/noahlorinczcomi/gent/commit/43520a09b047853bdf69d35f87aa890acac6dc6a) · [`6cbbe56`](https://github.com/noahlorinczcomi/gent/commit/6cbbe561fde8a6798f0fbef3a9354c774dece328) · [`5c10feb`](https://github.com/noahlorinczcomi/gent/commit/5c10feb0726af229c305896745b984faaa4cca30)

## 2026-04-19

- docs: add TL;DR section — [`fbd32ac`](https://github.com/noahlorinczcomi/gent/commit/fbd32ac9059bca1a0f2f52a67725742a11b68134)

## 2026-04-18

- feat: GenT CLI with R (`cli/` directory, pixi environment, `run.R`, `cli.R`, `utils.R`) — [`0bd6014`](https://github.com/noahlorinczcomi/gent/commit/0bd60146cfbe02740a299c3ac0eee0b486546ac7)

---

## 2025-10-26

- docs: update README — [`d053a31`](https://github.com/noahlorinczcomi/gent/commit/d053a3163837da983a3239d1f754442a89099717)

## 2025-10-18

- feat: add hg38 gene positional data and fix related bugs — [`bcf227c`](https://github.com/noahlorinczcomi/gent/commit/bcf227c4d2952014db7ce78e1ee2f0b21928d8eb)

## 2025-10-17

- feat: add build 38 option for gene positional index data — [`1802ae0`](https://github.com/noahlorinczcomi/gent/commit/1802ae0b89652bbc31e743e5961bb0911aad55ce)
- chore: merge from remote — [`ca75ae2`](https://github.com/noahlorinczcomi/gent/commit/ca75ae24005032a3c88af4e3065725e627b1cad7)

## 2025-09-12

- fix: bug fix — [`075274d`](https://github.com/noahlorinczcomi/gent/commit/075274d4a302d4ae02a4189f6ea58e3c20bb21c9)
- fix: update `functions.r` — [`03ebeb5`](https://github.com/noahlorinczcomi/gent/commit/03ebeb5b0fbee33730ee7dfe05629b5ea7551bec)
- chore: merge PR #11 — [`c32581f`](https://github.com/noahlorinczcomi/gent/commit/c32581f1ea66f08971dc1006cf7790c6c64ef1c1)

## 2025-09-10

- fix: bug with outputting SNP-gene pairs — [`38bd23a`](https://github.com/noahlorinczcomi/gent/commit/38bd23a9a7111c01a3fd52b2b8b110f286b7b069)
- fix: multiple bug fixes — [`a086402`](https://github.com/noahlorinczcomi/gent/commit/a086402bb3ead42d554da88b709f1ea7c2afafab) · [`7bd9ab4`](https://github.com/noahlorinczcomi/gent/commit/7bd9ab49ea1951f3d464bf8182aebf18c7bc8a4b)
- fix: bug when column names are duplicated — [`980e6f4`](https://github.com/noahlorinczcomi/gent/commit/980e6f43d356bf409642d30628ab1a96f04d718d)
- refactor: move helper functions to `R/functions.R` — [`30cf976`](https://github.com/noahlorinczcomi/gent/commit/30cf976ccf5f607258c20c949e1f2869959379ab) · [`83d7a63`](https://github.com/noahlorinczcomi/gent/commit/83d7a6302c1a935601fe0060c38c7427f0ced29f) · [`a10e599`](https://github.com/noahlorinczcomi/gent/commit/a10e5993c01b364205648639c7ef8bfdc56eb84a)
- fix: bug in `gene_clump()` — [`6b02fd1`](https://github.com/noahlorinczcomi/gent/commit/6b02fd1844eb99dd98956370782df777aed09e8f) · [`11d155e`](https://github.com/noahlorinczcomi/gent/commit/11d155e73a55e1da1fa4371b36a4819522265174)
- docs: update `.Rd` files (`mugent_pleio`, `mugent_ph`, `mugent`, `ld`) — [`7d84397`](https://github.com/noahlorinczcomi/gent/commit/7d843973fe9f70cc5f2bf63b6aeb0820f040579e) · [`1e0aecb`](https://github.com/noahlorinczcomi/gent/commit/1e0aecba4a0203d684eef236b18e9d07f807cd0f) · [`47b5a87`](https://github.com/noahlorinczcomi/gent/commit/47b5a877d5570458e0a7ec0b7285814923d65664) · [`38fd330`](https://github.com/noahlorinczcomi/gent/commit/38fd330ebb88b0fc6b4133dc5455ed39faecbb9b)

## 2025-09-09

- feat: add generic weighting feature to gent — [`4bc7f14`](https://github.com/noahlorinczcomi/gent/commit/4bc7f142190330394e8b5b6819163fa9feaa2bcd) · [`4916e0d`](https://github.com/noahlorinczcomi/gent/commit/4916e0dd462e64e5b0c1b7959f2370d45f528992)
- feat: add option for outputting SNP-gene pairs — [`6c51ca9`](https://github.com/noahlorinczcomi/gent/commit/6c51ca9b70fa5e5a98e2cfb3eb10bb171d1454b1) · [`b404ca2`](https://github.com/noahlorinczcomi/gent/commit/b404ca219f3e93b4e3423cdd96ab9b2f51c6fd90) · [`f2c157d`](https://github.com/noahlorinczcomi/gent/commit/f2c157d0211b527033e987a9434a2c8070276517)
- chore: merge PRs #9, #10 — [`2a927c5`](https://github.com/noahlorinczcomi/gent/commit/2a927c52f0a031056ffeae035b884cecbff6a1c0) · [`47393ad`](https://github.com/noahlorinczcomi/gent/commit/47393ada14e1ccebff071293ba9d60a111368b0e)

## 2025-09-08

- fix: multiple `helpers.r` patches (PRs #2–#8) — [`ab156b9`](https://github.com/noahlorinczcomi/gent/commit/ab156b964acc7bc9fa1061b6534cc29b2cc6d0a3) · [`a883f0b`](https://github.com/noahlorinczcomi/gent/commit/a883f0b622372299278aba720def2373c4735644) · [`75f3dc6`](https://github.com/noahlorinczcomi/gent/commit/75f3dc6196c2bb970a2fa5ce1bb00d46b784f243) · [`78cbf32`](https://github.com/noahlorinczcomi/gent/commit/78cbf321c424e8e23630efed8a667f0b07fb8f78) · [`4e1be2b`](https://github.com/noahlorinczcomi/gent/commit/4e1be2b6fa034c0d4e64b8881f8debef27089c92) · [`2837b45`](https://github.com/noahlorinczcomi/gent/commit/2837b458261573be06de89e4606c857b7dceb650)
- chore: merge PRs #2–#8 — [`99f3d1b`](https://github.com/noahlorinczcomi/gent/commit/99f3d1beb58b61fbdd5ad3fb37a3a2465eb4390b) · [`3fc8fdb`](https://github.com/noahlorinczcomi/gent/commit/3fc8fdb0f96704a75dfed8864fd39a9e0cebf9ad) · [`999fbf3`](https://github.com/noahlorinczcomi/gent/commit/999fbf3315199fc65fde364b2303bd2f9ef4a8f4) · [`8903906`](https://github.com/noahlorinczcomi/gent/commit/8903906db01aa526bcfa4c32ba1e2e4fe54d28af) · [`a3f256b`](https://github.com/noahlorinczcomi/gent/commit/a3f256b2cfbabb2b6999eb1bd56186a4eb9e3e88) · [`8a4d511`](https://github.com/noahlorinczcomi/gent/commit/8a4d51133b0499e5b7105e301b5cc89cfc6ee937)

## 2025-09-04

- feat: update `LD.fetch` — [`edfdab6`](https://github.com/noahlorinczcomi/gent/commit/edfdab679b775f4c2f73a54e5ef46dc2e874023b)
- chore: add files via upload — [`55d84a8`](https://github.com/noahlorinczcomi/gent/commit/55d84a8158f1c4d8023fee2451eb5e74dc63d357)

## 2025-09-03

- docs: update `.Rd` files (`mugent_pleio`, `mugent_ph`, `mugent`, `ld`) — [`9b96909`](https://github.com/noahlorinczcomi/gent/commit/9b96909ae06db6d01493d1aafa0aa65a1d8c76a4) · [`7a89911`](https://github.com/noahlorinczcomi/gent/commit/7a899114d2f98647fd4c3e07cd4928b1d6f93ca7) · [`cb03a65`](https://github.com/noahlorinczcomi/gent/commit/cb03a653fbe6707be2e851303df0447819ff671b) · [`889afca`](https://github.com/noahlorinczcomi/gent/commit/889afca22fdaa8dfc4e48ebd90078773b5dfce93)

## 2025-09-02

- feat: update `LD.fetch` — [`eac5592`](https://github.com/noahlorinczcomi/gent/commit/eac55920a5c94d5efcf85c44b18db509c3e889ad)

## 2025-08-25

- feat: restrict analysis to autosomes only — [`5169320`](https://github.com/noahlorinczcomi/gent/commit/51693208bc45244c225a40345bd4b21eb609c60a)

## 2025-08-23

- refactor: rename Z-statistic parameters in `gent_genomewide()` and `mugent_genomewide()` — [`c80782e`](https://github.com/noahlorinczcomi/gent/commit/c80782e3233d704beb2a1b0dea6adf444fd76442)
- refactor: update argument names — [`be2dd34`](https://github.com/noahlorinczcomi/gent/commit/be2dd34590a4ee43a54ff84b600073948a579a43)

## 2025-08-22

- feat: update `genomewide.R` — [`79bbf50`](https://github.com/noahlorinczcomi/gent/commit/79bbf50270583180018dcd894866bdb61b0f042f) · [`80a09ff`](https://github.com/noahlorinczcomi/gent/commit/80a09ffee0d2a65655cf74af0d8f5bda29562fca)

## 2025-08-21

- feat: update `genomewide.R` — [`6ae873c`](https://github.com/noahlorinczcomi/gent/commit/6ae873cb74df9cc784708f8df32695da1c6dbe23)
- chore: add files via upload — [`87e6d38`](https://github.com/noahlorinczcomi/gent/commit/87e6d3870887ef48e235419c1b8da591b2a8aee6)
- docs: update README — [`fe3dd3d`](https://github.com/noahlorinczcomi/gent/commit/fe3dd3d4974e9e24149e81db296bac6a6d9d4303) · [`96dd1a5`](https://github.com/noahlorinczcomi/gent/commit/96dd1a5369be1d609b535f36d90dc49f8a031421) · [`1a1fb0b`](https://github.com/noahlorinczcomi/gent/commit/1a1fb0bb14b4ac1632f773b2a542f06799cb9823)

## 2025-08-19

- feat: add in-progress genome-wide functions — [`15b1ff0`](https://github.com/noahlorinczcomi/gent/commit/15b1ff0faf4d485165056e196786d0189892cc33)
- chore: add files via upload — [`da1373e`](https://github.com/noahlorinczcomi/gent/commit/da1373ec349605f5c8b0d6bb4206223eb8fd2314)

## 2025-08-15

- chore: add files via upload — [`97014b8`](https://github.com/noahlorinczcomi/gent/commit/97014b807b68a5998d20adf3db05f22767b74b37)

## 2025-08-06

- feat: update in-progress genome-wide functions — [`622e78f`](https://github.com/noahlorinczcomi/gent/commit/622e78f97fd7efdddee14401ecee887b82bc0dc9) · [`103c6c4`](https://github.com/noahlorinczcomi/gent/commit/103c6c40d2706e62e028c6eba4f730e46fbe6c84)

## 2025-07-30

- fix: update `helpers.r` — [`269fff1`](https://github.com/noahlorinczcomi/gent/commit/269fff1fa0840239b247716336333d8725bd5ff5) · [`55aca8a`](https://github.com/noahlorinczcomi/gent/commit/55aca8ac7bc085647bb834b3f463de991c4c95b0) · [`68e5992`](https://github.com/noahlorinczcomi/gent/commit/68e5992d59236a4e00667a8d8427c141ac6af8c7)

## 2025-07-29

- chore: add files via upload — [`b933bfe`](https://github.com/noahlorinczcomi/gent/commit/b933bfe1aac7702485da11d49b1c03281785d5b1) · [`6a9f3b9`](https://github.com/noahlorinczcomi/gent/commit/6a9f3b94ed24fc36be9a5da98dbc82feffc7b77b) · [`da8c1a4`](https://github.com/noahlorinczcomi/gent/commit/da8c1a49fc22b9b4790940a694555b9bbe9109ac) · [`02c84d5`](https://github.com/noahlorinczcomi/gent/commit/02c84d5fc7ae44ae985b545235915c4d7d931b0f)
- docs: update README — [`8c4fe89`](https://github.com/noahlorinczcomi/gent/commit/8c4fe893c0c351d4ce7be29718a01ad3b826ef3c) · [`7f5585e`](https://github.com/noahlorinczcomi/gent/commit/7f5585e1589472d27845b4e8f3ea43a7ad053f84) · [`012ea5b`](https://github.com/noahlorinczcomi/gent/commit/012ea5b0c7b9d4154acbfddbdc3e9195b4cc6588) · [`2311f23`](https://github.com/noahlorinczcomi/gent/commit/2311f23c82f16a60c35348e40353b764c5389049)

## 2025-07-28

- chore: add files via upload — [`dea6464`](https://github.com/noahlorinczcomi/gent/commit/dea6464486763fef3694e5c37d67241946c60519)

## 2025-07-24

- chore: add files via upload — [`31f5fbd`](https://github.com/noahlorinczcomi/gent/commit/31f5fbdc39730b6c9bdf8ec20488d9b1493f9e75)

## 2025-07-23

- docs: update README — [`e2496fd`](https://github.com/noahlorinczcomi/gent/commit/e2496fde82ba212dcf7e5cd603a22a597b015e77) · [`8515535`](https://github.com/noahlorinczcomi/gent/commit/851553501d33893da30d9714bbece331ccf24a25)

## 2025-07-22

- chore: rename plot assets (`qq.png` → `gent_qq.png`, `manhattan.png` → `gent_manhattan.png`) — [`e944234`](https://github.com/noahlorinczcomi/gent/commit/e944234bad39596f35c9d995cb2d1fdd7c2f5709) · [`a1a309b`](https://github.com/noahlorinczcomi/gent/commit/a1a309b6484500dabd9b6450fbbd9d331cb3e0e9)
- chore: add files via upload — [`d8cab5e`](https://github.com/noahlorinczcomi/gent/commit/d8cab5e8361f8aced4e3b6b9d9eafa25189bfe5f)
- docs: update README — [`4f979d9`](https://github.com/noahlorinczcomi/gent/commit/4f979d9c71a1b3f9fe8bf9b4b79b9216eb4fb301)

## 2025-07-17

- chore: remove old overview files (`gent_overview`, `mugent_overview`, `xgent_overview` — PNG and PDF) — [`97449208`](https://github.com/noahlorinczcomi/gent/commit/97449208dc774e3d7bc0348f9c1233d1d601521c) · [`f984fa8`](https://github.com/noahlorinczcomi/gent/commit/f984fa88b9942e25dd299089e0fa51c9557232ee) · [`adf3ad0`](https://github.com/noahlorinczcomi/gent/commit/adf3ad0b62c7805aed87ac2371b5e141ef4ce69d) · [`f6334f7`](https://github.com/noahlorinczcomi/gent/commit/f6334f7f74f7a041dd66f5dcd14a25ea011292d2) · [`8069e6d`](https://github.com/noahlorinczcomi/gent/commit/8069e6da9bc87de52ef82f53e171e8a894e7f6a1) · [`6ab1454`](https://github.com/noahlorinczcomi/gent/commit/6ab14540c7d73147650ebdd93c26c58042a493dd)
- chore: add files via upload — [`7214f3d`](https://github.com/noahlorinczcomi/gent/commit/7214f3dbf25ea85f60793387c85d09dc07dcbf65) · [`75f0adc`](https://github.com/noahlorinczcomi/gent/commit/75f0adc7b2f8a79efafdad93121db21e6a438140) · [`d82bc01`](https://github.com/noahlorinczcomi/gent/commit/d82bc01eca4467c1e501d7f80d3a1952386111e5)
- feat: update `functions.r` — [`2fdce25`](https://github.com/noahlorinczcomi/gent/commit/2fdce252b05b42171d926cbfeab2c36f4dd4da13)
- docs: update `gent.Rd` and README — [`514b1f1`](https://github.com/noahlorinczcomi/gent/commit/514b1f153dba9e1c66d14572f42961249cb677d3) · [`c72266c`](https://github.com/noahlorinczcomi/gent/commit/c72266c0fc9a84d14610a52f0bca78476661980d) · [`7a01b1f`](https://github.com/noahlorinczcomi/gent/commit/7a01b1f84a42f9f411ee3aad1d78d63049d76ff7) · [`65ce314`](https://github.com/noahlorinczcomi/gent/commit/65ce31423515c2c6c994e5779842565acc241618) · [`225f35d`](https://github.com/noahlorinczcomi/gent/commit/225f35db042a21b362d20d23b515486452002071)

## 2025-07-15

- docs: update README — [`5297eea`](https://github.com/noahlorinczcomi/gent/commit/5297eeabfd638cd0b814e912844191d0afca1316)

## 2025-07-14

- feat: update `functions.r` — [`1b95500`](https://github.com/noahlorinczcomi/gent/commit/1b955000bc1e735328ddf6f2048d2a7400724f86) · [`26daaf7`](https://github.com/noahlorinczcomi/gent/commit/26daaf7ae688ac88d92019925ca51758dba4fff5) · [`42d5498`](https://github.com/noahlorinczcomi/gent/commit/42d5498f1fa89845a5c65935a71d9209f52a67c8) · [`443821a`](https://github.com/noahlorinczcomi/gent/commit/443821a4edc68e918b005652a0b594e8b7b11684)
- chore: add files via upload — [`41dac5b`](https://github.com/noahlorinczcomi/gent/commit/41dac5b3a6d99cdf5ccde097e519a1da69511fe9) · [`2e78c16`](https://github.com/noahlorinczcomi/gent/commit/2e78c1617ff8c7920ebfccf52cfd0582f75639e5)
- docs: update README — [`1bbbcf2`](https://github.com/noahlorinczcomi/gent/commit/1bbbcf26dbca2936fa7c91a3af2dac54fa6ffd1b) · [`be32665`](https://github.com/noahlorinczcomi/gent/commit/be3266598d0c0719e32fee37a91c046e8cc820ca) · [`467a288`](https://github.com/noahlorinczcomi/gent/commit/467a288f5b64bffd53a97757bc18bf90baacddc3)

## 2025-07-01

- chore: merge PR #1 from tciv/main — [`c4c4eea`](https://github.com/noahlorinczcomi/gent/commit/c4c4eead15aa267672df964f833a11809d84c828)

## 2025-06-30

- fix: two bugs in `xGenT` — incorrect parameter name (`xqtl_Z` vs `eqtl_Z`) and broken if-else structure preventing xGenT from running — [`5429ede`](https://github.com/noahlorinczcomi/gent/commit/5429ede1f1a731ff3634d7f4ad61e30ea6ae389f)

## 2025-06-23

- docs: update README — [`43800d8`](https://github.com/noahlorinczcomi/gent/commit/43800d8ea1be99bf14781c73685f65cc07e261b5)

---

## 2025-04-26

- docs: update README — [`860fb33`](https://github.com/noahlorinczcomi/gent/commit/860fb3314cb47e16c93d1068e40e4a6985cd17fa)

## 2025-02-27

- docs: update README — [`554f2b9`](https://github.com/noahlorinczcomi/gent/commit/554f2b9050517ad50b7cbc0c837b84349d7b870b) · [`21d5634`](https://github.com/noahlorinczcomi/gent/commit/21d5634e96c636493204a17b3716cd3fd8a1fcc2)

---

## 2024-12-10

- docs: update README — [`237c5f4`](https://github.com/noahlorinczcomi/gent/commit/237c5f4b70d2ea6f6679de9dd1dfa9589536c543) · [`41a1400`](https://github.com/noahlorinczcomi/gent/commit/41a1400e3ab37565eda6d8e76b4f21274bf3a688) · [`5eae83e`](https://github.com/noahlorinczcomi/gent/commit/5eae83effc24efb5fa2529351dd2db86878c6701)

## 2024-10-09

- docs: update README — [`bd41f7d`](https://github.com/noahlorinczcomi/gent/commit/bd41f7d0153fd53e2b517e1682d23ad121a16700) · [`b876aa4`](https://github.com/noahlorinczcomi/gent/commit/b876aa4dc46e662037c7ecc276451d9c1560bddc) · [`346cf15`](https://github.com/noahlorinczcomi/gent/commit/346cf1563b0595bb79f6a883697ccb29cac52a1d)

## 2024-08-14

- docs: update README — [`d38e3b3`](https://github.com/noahlorinczcomi/gent/commit/d38e3b3618e3382a887773da16b2806e125a9cf1) · [`7a1e73f`](https://github.com/noahlorinczcomi/gent/commit/7a1e73f4ef8aed756bcde2cc3c7d4ec9e7641a1b) · [`b0a642e`](https://github.com/noahlorinczcomi/gent/commit/b0a642e29d73cedbee3563050a48823bf8dbec8e)

## 2024-08-13

- feat: initial file upload — [`db5d6ae`](https://github.com/noahlorinczcomi/gent/commit/db5d6aeba7e715bb7d2c116900049dd65d3cd75c) · [`c756bf9`](https://github.com/noahlorinczcomi/gent/commit/c756bf9ae4bb5b6a553a295b33fe2f49e56d019e)
- chore: rename `example_mugenT_data.Rds` → `example_MuGenT_data.Rds` — [`4454280`](https://github.com/noahlorinczcomi/gent/commit/44542807a9d2f168dc1c343f283f5e7bb620ac5a)
- docs: create README, initial updates — [`68d0992`](https://github.com/noahlorinczcomi/gent/commit/68d099232ea2f43014db45bcdd8d1691e1cf6c45) · [`024cc17`](https://github.com/noahlorinczcomi/gent/commit/024cc1784755b4a0a3e7e63aa2327c5ec2c57e92) · [`f6271cc`](https://github.com/noahlorinczcomi/gent/commit/f6271cc07b905b976750cff158380ace202ba1f2)

## 2024-08-12

- chore: initial file upload — [`415b135`](https://github.com/noahlorinczcomi/gent/commit/415b135d25944f9ec4e7bc5f68bbb9388961af68)
- feat: update `DESCRIPTION` — [`474f89b`](https://github.com/noahlorinczcomi/gent/commit/474f89b340503fab0470c72b5b5a36e2d59b621a) · [`c0b44cb`](https://github.com/noahlorinczcomi/gent/commit/c0b44cbcd8b44ba272e6a9fbb352c86010928743)

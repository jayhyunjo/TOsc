# Toy-free Asimov cross-check (2026-11-20)

## What was run
`asimov_curve.cxx`: for one dm2, profile the Asimov Dchi2 D(x) over the
t14/t24 family at fixed sin^2 2theta_mue = x, then locate the crossings
D = 3.841 (asymptotic median CLs limit) and D = 7.438 / 1.994 (the -1/+1
sigma band edges). No toys at all.

## Official grid, read from the Zenodo release header
`microboone_material_gridscan_numi_dm2_t14_t24_dchi2.txt` (2.4 GB, record
17161263), 100 x 4000 x 100 in (dm2, sin^2 theta14, sin^2 theta24):
  dm2  : 0.0104713 to 95.4993,     0.04 dex steps
  t14  : 0.000100115 to 0.998849,  0.001 dex steps
  t24  : 0.000104713 to 0.954993,  0.04 dex steps
So the production scan never reached the t24 = 1 corner where numu
disappearance vanishes identically. Our family construction did.

## Result 1: the t24 corner does not matter
Capping the profiling at the official t24 max 0.954993 changes the Asimov
limit by less than 0.1 percent at every dm2 tested (0.3 to 80). The
profiled minimum is interior, near t24 ~ sqrt(x)/2 (about 0.02), where the
nu_e disappearance cost (x/t24) balances the numu disappearance cost (4*t24).
The t24 range question is therefore settled and is NOT the explanation.

## Result 2: where the Asimov curve sits
ratio = ours / published, at D = 3.841:
  dm2    vs gh_median_val   vs gh_asimov
  0.30        1.023            1.090
  0.60        1.019            1.079
  1.00        1.025            1.068
  1.50        1.088            0.951
  2.37        1.197            0.838
  4.00        1.314            0.801
  10.0        1.195            0.841
  30.0        1.261            0.808
  80.0        1.247            0.809
Band width from the same curve: 0.284 to 0.300 dex, against 0.295 to 0.317
published. The width is reproduced to a few percent at every dm2.

## Caveat that limits Result 2
The published gh_asimov and gh_median_val differ from each other by up to
56 percent at high dm2, so at most one of them can be the asymptotic Asimov
median, and our curve lands between them. Our own toy median is only 8.5
percent weak at high dm2 while our Asimov curve is 20 to 25 percent weak,
so the asymptotic relation D = 3.841 is itself not accurate in this regime
and the Asimov curve cannot by itself localise the discrepancy.

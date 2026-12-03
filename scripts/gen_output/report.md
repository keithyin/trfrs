# trfrs criteria tables: PM=90/95/99/100 generation report

- Monte Carlo trials per (k, p): 60000
- nominal pI per PM: {75: 0.2, 80: 0.1, 90: 0.05, 95: 0.05, 99: 0.02, 100: 0.01}

## Band layout and k+1 rule
### PM=90
  k=4: band start d=1, sum criterion at start = 11 (rule requires >= 5) -> OK
  k=5: band start d=30, sum criterion at start = 16 (rule requires >= 6) -> OK
  k=7: band start d=44, sum criterion at start = 19 (rule requires >= 8) -> OK
  k=9: band start d=160, sum criterion at start = 80 (rule requires >= 10) -> OK
### PM=95
  k=4: band start d=1, sum criterion at start = 15 (rule requires >= 5) -> OK
  k=6: band start d=30, sum criterion at start = 21 (rule requires >= 7) -> OK
  k=8: band start d=44, sum criterion at start = 28 (rule requires >= 9) -> OK
  k=10: band start d=160, sum criterion at start = 115 (rule requires >= 11) -> OK
### PM=99
  k=4: band start d=1, sum criterion at start = 19 (rule requires >= 5) -> OK
  k=7: band start d=30, sum criterion at start = 27 (rule requires >= 8) -> OK
  k=9: band start d=44, sum criterion at start = 39 (rule requires >= 10) -> OK
  k=10: band start d=160, sum criterion at start = 151 (rule requires >= 11) -> OK
### PM=100
  k=4: band start d=1, sum criterion at start = 21 (rule requires >= 5) -> OK
  k=8: band start d=30, sum criterion at start = 31 (rule requires >= 9) -> OK
  k=10: band start d=44, sum criterion at start = 45 (rule requires >= 11) -> OK

## Calibration against shipped PM=75/80 tables

### SUMDATA75
- exact matches: 970/2000; deviation set: [0, 1]; worst |dev|=1 at d=1, 2, 3, 4, 5, 6, 7, 8

### SUM cross-check vs exact DP quantile: SUMDATA75 (reference table)

- band k=3 (d 1..29): deviation set [-1, 0], worst |dev|=1, exact<k+1 at 0 distances (floor applies)
- band k=4 (d 30..43): deviation set [-1, 0], worst |dev|=1, exact<k+1 at 0 distances (floor applies)
- band k=5 (d 44..159): deviation set [-1, 0], worst |dev|=1, exact<k+1 at 0 distances (floor applies)
- band k=7 (d 160..2000): deviation set [-2, -1], worst |dev|=2, exact<k+1 at 0 distances (floor applies)
### SUM cross-check vs exact DP quantile: SUMDATA75 (generated, normal approx)

- band k=3 (d 1..29): deviation set [0], worst |dev|=0, exact<k+1 at 0 distances (floor applies)
- band k=4 (d 30..43): deviation set [-1, 0], worst |dev|=1, exact<k+1 at 0 distances (floor applies)
- band k=5 (d 44..159): deviation set [-1, 0, 1], worst |dev|=1, exact<k+1 at 0 distances (floor applies)
- band k=7 (d 160..2000): deviation set [-1, 0], worst |dev|=1, exact<k+1 at 0 distances (floor applies)

### WAITDATA75 (pI_nom=0.2)
- exact matches: 323/2000; |dev|<=1: 910; |dev|<=2: 1253; |dev|<=3: 1416; deviation range: [-14, 5]; worst |dev|=14 at d=175
- per-band anchors (d: k, n, q95, slack, W_wait, y, W_apparent, W_generated vs W_reference | conditioned on R>=c, m sequences):
    d=1: k=3 n=21 q95=12 slack=1 W_wait=13 y=-1 W_app=22 W=13 (reference 15) [c=5, m=58831]
    d=15: k=3 n=21 q95=12 slack=3 W_wait=15 y=-1 W_app=22 W=15 (reference 15) [c=5, m=58831]
    d=29: k=3 n=30 q95=12 slack=5 W_wait=17 y=10 W_app=20 W=17 (reference 15) [c=10, m=58355]
    d=30: k=4 n=31 q95=20 slack=5 W_wait=25 y=-1 W_app=32 W=25 (reference 25) [c=6, m=58054]
    d=36: k=4 n=37 q95=20 slack=6 W_wait=26 y=8 W_app=29 W=26 (reference 26) [c=8, m=58500]
    d=43: k=4 n=44 q95=20 slack=6 W_wait=26 y=14 W_app=30 W=26 (reference 26) [c=11, m=58325]
    d=44: k=5 n=45 q95=32 slack=6 W_wait=38 y=-1 W_app=46 W=38 (reference 37) [c=7, m=57719]
    d=101: k=5 n=102 q95=32 slack=10 W_wait=42 y=58 W_app=44 W=42 (reference 42) [c=27, m=57817]
    d=159: k=5 n=160 q95=32 slack=12 W_wait=44 y=115 W_app=45 W=44 (reference 44) [c=50, m=57568]
    d=160: k=7 n=161 q95=68 slack=13 W_wait=81 y=69 W_app=92 W=81 (reference 93) [c=24, m=57817]
    d=1080: k=7 n=1081 q95=68 slack=33 W_wait=101 y=982 W_app=99 W=99 (reference 100) [c=286, m=57319]
    d=2000: k=7 n=2001 q95=68 slack=46 W_wait=114 y=1896 W_app=105 W=105 (reference 100) [c=567, m=57132]

### SUMDATA80
- exact matches: 731/2000; deviation set: [0, 1]; worst |dev|=1 at d=21, 22, 23, 24, 25, 27, 29, 31

### SUM cross-check vs exact DP quantile: SUMDATA80 (reference table)

- band k=4 (d 1..29): deviation set [-1, 0], worst |dev|=1, exact<k+1 at 0 distances (floor applies)
- band k=5 (d 30..159): deviation set [-1, 0, 1], worst |dev|=1, exact<k+1 at 0 distances (floor applies)
- band k=7 (d 160..2000): deviation set [-1, 0], worst |dev|=1, exact<k+1 at 0 distances (floor applies)
### SUM cross-check vs exact DP quantile: SUMDATA80 (generated, normal approx)

- band k=4 (d 1..29): deviation set [0, 1], worst |dev|=1, exact<k+1 at 0 distances (floor applies)
- band k=5 (d 30..159): deviation set [0, 1], worst |dev|=1, exact<k+1 at 0 distances (floor applies)
- band k=7 (d 160..2000): deviation set [-1, 0], worst |dev|=1, exact<k+1 at 0 distances (floor applies)

### WAITDATA80 (pI_nom=0.1)
- exact matches: 532/2000; |dev|<=1: 1250; |dev|<=2: 1509; |dev|<=3: 1595; deviation range: [-10, 6]; worst |dev|=10 at d=169, 175, 184, 187, 188
- per-band anchors (d: k, n, q95, slack, W_wait, y, W_apparent, W_generated vs W_reference | conditioned on R>=c, m sequences):
    d=1: k=4 n=21 q95=16 slack=0 W_wait=16 y=-1 W_app=22 W=16 (reference 18) [c=5, m=57987]
    d=15: k=4 n=21 q95=16 slack=2 W_wait=18 y=-1 W_app=22 W=18 (reference 18) [c=5, m=57987]
    d=29: k=4 n=30 q95=16 slack=3 W_wait=19 y=5 W_app=25 W=19 (reference 19) [c=9, m=58233]
    d=30: k=5 n=31 q95=24 slack=3 W_wait=27 y=-1 W_app=32 W=27 (reference 28) [c=6, m=58056]
    d=94: k=5 n=95 q95=24 slack=7 W_wait=31 y=60 W_app=35 W=31 (reference 31) [c=36, m=57672]
    d=159: k=5 n=160 q95=24 slack=9 W_wait=33 y=124 W_app=36 W=33 (reference 33) [c=69, m=57506]
    d=160: k=7 n=161 q95=46 slack=9 W_wait=55 y=96 W_app=65 W=55 (reference 62) [c=43, m=57586]
    d=1080: k=7 n=1081 q95=46 slack=23 W_wait=69 y=1013 W_app=68 W=68 (reference 66) [c=420, m=57497]
    d=2000: k=7 n=2001 q95=46 slack=32 W_wait=78 y=1927 W_app=74 W=74 (reference 68) [c=818, m=57122]

## Generated PM=90
- bands: [(4, 1), (5, 30), (7, 44), (9, 160)], nominal pI = 0.05
### SUM cross-check vs exact DP quantile: SUMDATA90 (generated, normal approx)

- band k=4 (d 1..29): deviation set [0, 1], worst |dev|=1, exact<k+1 at 0 distances (floor applies)
- band k=5 (d 30..43): deviation set [0, 1], worst |dev|=1, exact<k+1 at 0 distances (floor applies)
- band k=7 (d 44..159): deviation set [1, 2], worst |dev|=2, exact<k+1 at 0 distances (floor applies)
- band k=9 (d 160..2000): deviation set [1, 2], worst |dev|=2, exact<k+1 at 0 distances (floor applies)
- per-band anchors (d: k, n, q95, slack, W_wait, y, W_apparent, W, sum):
    d=1: k=4 n=21 q95=10 slack=0 W_wait=10 y=-1 W_app=22 W=10 sum=11
    d=15: k=4 n=21 q95=10 slack=1 W_wait=11 y=-1 W_app=22 W=11 sum=11
    d=29: k=4 n=30 q95=10 slack=2 W_wait=12 y=-1 W_app=31 W=12 sum=18
    d=30: k=5 n=31 q95=14 slack=2 W_wait=16 y=-1 W_app=32 W=16 sum=16
    d=36: k=5 n=37 q95=14 slack=3 W_wait=17 y=-1 W_app=38 W=17 sum=21
    d=43: k=5 n=44 q95=14 slack=3 W_wait=17 y=9 W_app=35 W=17 sum=26
    d=44: k=7 n=45 q95=23 slack=3 W_wait=26 y=-1 W_app=46 W=26 sum=19
    d=101: k=7 n=102 q95=23 slack=5 W_wait=28 y=60 W_app=42 W=28 sum=57
    d=159: k=7 n=160 q95=23 slack=6 W_wait=29 y=118 W_app=42 W=29 sum=97
    d=160: k=9 n=161 q95=35 slack=6 W_wait=41 y=108 W_app=53 W=41 sum=80
    d=1080: k=9 n=1081 q95=35 slack=16 W_wait=51 y=1026 W_app=55 W=51 sum=675
    d=2000: k=9 n=2001 q95=35 slack=23 W_wait=58 y=1938 W_app=63 W=58 sum=1290

## Generated PM=95
- bands: [(4, 1), (6, 30), (8, 44), (10, 160)], nominal pI = 0.05
### SUM cross-check vs exact DP quantile: SUMDATA95 (generated, normal approx)

- band k=4 (d 1..29): deviation set [0, 1], worst |dev|=1, exact<k+1 at 0 distances (floor applies)
- band k=6 (d 30..43): deviation set [0, 1], worst |dev|=1, exact<k+1 at 0 distances (floor applies)
- band k=8 (d 44..159): deviation set [1, 2], worst |dev|=2, exact<k+1 at 0 distances (floor applies)
- band k=10 (d 160..2000): deviation set [2, 3], worst |dev|=3, exact<k+1 at 0 distances (floor applies)
- per-band anchors (d: k, n, q95, slack, W_wait, y, W_apparent, W, sum):
    d=1: k=4 n=21 q95=8 slack=0 W_wait=8 y=-1 W_app=22 W=8 sum=15
    d=15: k=4 n=21 q95=8 slack=1 W_wait=9 y=-1 W_app=22 W=9 sum=15
    d=29: k=4 n=30 q95=8 slack=2 W_wait=10 y=-1 W_app=31 W=10 sum=23
    d=30: k=6 n=31 q95=12 slack=2 W_wait=14 y=-1 W_app=32 W=14 sum=21
    d=36: k=6 n=37 q95=12 slack=3 W_wait=15 y=-1 W_app=38 W=15 sum=26
    d=43: k=6 n=44 q95=12 slack=3 W_wait=15 y=-1 W_app=45 W=15 sum=32
    d=44: k=8 n=45 q95=18 slack=3 W_wait=21 y=-1 W_app=46 W=21 sum=28
    d=101: k=8 n=102 q95=18 slack=5 W_wait=23 y=36 W_app=66 W=23 sum=75
    d=159: k=8 n=160 q95=18 slack=6 W_wait=24 y=94 W_app=66 W=24 sum=124
    d=160: k=10 n=161 q95=26 slack=6 W_wait=32 y=92 W_app=69 W=32 sum=115
    d=1080: k=10 n=1081 q95=26 slack=16 W_wait=42 y=1012 W_app=69 W=42 sum=882
    d=2000: k=10 n=2001 q95=26 slack=23 W_wait=49 y=1923 W_app=78 W=49 sum=1661

## Generated PM=99
- bands: [(4, 1), (7, 30), (9, 44), (10, 160)], nominal pI = 0.02
### SUM cross-check vs exact DP quantile: SUMDATA99 (generated, normal approx)

- band k=4 (d 1..29): deviation set [0], worst |dev|=0, exact<k+1 at 0 distances (floor applies)
- band k=7 (d 30..43): deviation set [1, 2], worst |dev|=2, exact<k+1 at 0 distances (floor applies)
- band k=9 (d 44..159): deviation set [1, 2], worst |dev|=2, exact<k+1 at 0 distances (floor applies)
- band k=10 (d 160..2000): deviation set [1, 2], worst |dev|=2, exact<k+1 at 0 distances (floor applies)
- per-band anchors (d: k, n, q95, slack, W_wait, y, W_apparent, W, sum):
    d=1: k=4 n=21 q95=4 slack=0 W_wait=4 y=-1 W_app=22 W=4 sum=19
    d=15: k=4 n=21 q95=4 slack=1 W_wait=5 y=-1 W_app=22 W=5 sum=19
    d=29: k=4 n=30 q95=4 slack=1 W_wait=5 y=-1 W_app=31 W=5 sum=28
    d=30: k=7 n=31 q95=9 slack=1 W_wait=10 y=-1 W_app=32 W=10 sum=27
    d=36: k=7 n=37 q95=9 slack=1 W_wait=10 y=-1 W_app=38 W=10 sum=33
    d=43: k=7 n=44 q95=9 slack=2 W_wait=11 y=-1 W_app=45 W=11 sum=39
    d=44: k=9 n=45 q95=13 slack=2 W_wait=15 y=-1 W_app=46 W=15 sum=39
    d=101: k=9 n=102 q95=13 slack=3 W_wait=16 y=-1 W_app=103 W=16 sum=94
    d=159: k=9 n=160 q95=13 slack=4 W_wait=17 y=-1 W_app=161 W=17 sum=151
    d=160: k=10 n=161 q95=16 slack=4 W_wait=20 y=-1 W_app=162 W=20 sum=151
    d=1080: k=10 n=1081 q95=16 slack=10 W_wait=26 y=778 W_app=303 W=26 sum=1051
    d=2000: k=10 n=2001 q95=16 slack=14 W_wait=30 y=1687 W_app=314 W=30 sum=1953

## Generated PM=100
- bands: [(4, 1), (8, 30), (10, 44)], nominal pI = 0.01
- closed form at p=1 (no Monte Carlo): SUMDATA[d] = max(d, 20) + 1; WAITDATA[d] = 2 (W_wait = k + indel slack >= 4, W_apparent = 2)
### SUM cross-check vs exact DP quantile: SUMDATA100 (generated, normal approx)

- band k=4 (d 1..29): deviation set [0], worst |dev|=0, exact<k+1 at 0 distances (floor applies)
- band k=8 (d 30..43): deviation set [0], worst |dev|=0, exact<k+1 at 0 distances (floor applies)
- band k=10 (d 44..2000): deviation set [0], worst |dev|=0, exact<k+1 at 0 distances (floor applies)
- per-band anchors (d: k, n, q95, slack, W_wait, y, W_apparent, W, sum):
    d=1: k=4 n=21 q95=4 slack=0 W_wait=4 y=19 W_app=2 W=2 sum=21
    d=15: k=4 n=21 q95=4 slack=0 W_wait=4 y=19 W_app=2 W=2 sum=21
    d=29: k=4 n=30 q95=4 slack=1 W_wait=5 y=28 W_app=2 W=2 sum=30
    d=30: k=8 n=31 q95=8 slack=1 W_wait=9 y=29 W_app=2 W=2 sum=31
    d=36: k=8 n=37 q95=8 slack=1 W_wait=9 y=35 W_app=2 W=2 sum=37
    d=43: k=8 n=44 q95=8 slack=1 W_wait=9 y=42 W_app=2 W=2 sum=44
    d=44: k=10 n=45 q95=10 slack=1 W_wait=11 y=43 W_app=2 W=2 sum=45
    d=1022: k=10 n=1023 q95=10 slack=7 W_wait=17 y=1021 W_app=2 W=2 sum=1023
    d=2000: k=10 n=2001 q95=10 slack=10 W_wait=20 y=1999 W_app=2 W=2 sum=2001


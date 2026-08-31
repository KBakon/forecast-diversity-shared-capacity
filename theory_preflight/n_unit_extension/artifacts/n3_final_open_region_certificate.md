# N=3 final open-region certificate

The full existing positive-volume box is certified.

## Geometry

- `s_L-s_C` lower bound: `1341/1000000`
- `s_C-tau` lower bound: `63839/1000000`
- `tau` lower bound: `159/2000`
- `h` lower bound: `39/50`
- `S` lower bound: `455339/1000000`
- `2s_C-3tau` lower bound: `22089/500000`

## Global minimum for `N_C_to_L(3)`

- exact lower bound: `9082510963903/15455300000000000`
- decimal: `0.000587663194108`
- conservative normalized lower bound using total expected operating cost upper bound `3`: `9082510963903/46365900000000000`
- distance from zero: `9082510963903/15455300000000000`

## Equilibrium classification

- `m=0` fails because `N_L_to_C(0) <= -65413879351/3674712000000 < 0`
- `m=1` fails because `N_L_to_C(1) <= -283993711256639/30910600000000000 < 0`
- `m=2` fails because `N_L_to_C(2) = -N_C_to_L(3) < 0`
- `m=3` is a pure Nash equilibrium because `N_C_to_L(3) >= 9082510963903/15455300000000000 > 0`

Therefore `m=3` is the unique equilibrium load.

## Planner classification

- `P_0 >= 248211039/12500000000 > 0`
- `P_1 >= 58442539/25000000000 > 0`
- `P_3 >= 2400198999/280000000000 > 0`

Therefore `m=2` is the unique planner load.

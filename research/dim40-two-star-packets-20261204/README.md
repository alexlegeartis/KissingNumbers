# Four 40D repair targets, each worth eight net star/root directions

[Carder’s 1,139,175-point witness](../carder/) has a five-block structure on five groups of eight coordinates. In each of four cases, one irregular octad is the **only** support that blocks two additional star families. The two stars intersect that octad in complementary tetrads. Each family has 16 compatible signings. Taken together they displace 24 of Carder’s signed roots, for a net star/root gain of **eight**.

| Octad mask (hexadecimal) | New star centres (zero-based) |
| --- | --- |
| `0x0212101212` | 25, 28 |
| `0x0405010505` | 24, 26 |
| `0x0888808888` | 27, 31 |
| `0x4060206060` | 29, 30 |

This is **not a new lower bound**. Simply deleting the blocking octad costs 128 directions, leaving 1,139,055. A repair that adds **121** directions would beat Carder. A complete replacement of the octad, with no other deletions, would give **1,139,183**. The four packets are certified separately.

The replay checks the star signings, the exact star/root debits, the angular tests against the retained octads and the forty central daughters, and the dense interface. Run `python3 -B verify.py` with NumPy from this directory. Nothing is downloaded.

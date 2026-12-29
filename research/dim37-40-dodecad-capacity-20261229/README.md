# Exact sizes of the dense layers over the 36-bit dodecad code

Fix the shortened code $K$ from the [38D and 39D construction](../../verifications/improved/dim38-39-dodecad/). Use **arbitrary complete translates** of $K$ in 36 bits. Turn zero into $+1$ and one into $-1$. Append a vector of length two, called a head, chosen from the two ends of each of $k$ mutually perpendicular axes. Use a single head throughout each translate. Require angles of at least 60 degrees.

| Dimension | Maximum translates | Maximum dense points |
| ---: | ---: | ---: |
| 37 | 24 | 196,608 |
| 38 | 40 | 327,680 |
| 39 | 56 | 458,752 |
| 40 | 72 | 589,824 |

The two middle rows explain why a new choice of translates cannot improve the published dense layers. In 40D the [five 32-sign banks](../../verifications/improved/dim38-40-two-projective-lines/) already give 655,360 points, a gap of 65,536. These upper bounds concern only the specified dense layers. Changing the code, splitting translates or changing the head geometry falls outside the proof. No compatibility with sparse layers is required here.

Run `python3 -B check.py` with Python 3.10+ and NumPy from this directory. The script constructs its own distance table and checks both bounds for each row.

## One head

Every point has squared norm 40. Two bodies at Hamming distance $w$ have product $36-2w$. The required minimum distances for equal, perpendicular and opposite heads are therefore 10, 8 and 6. In particular a translate cannot occur twice.

Work in the quotient of the 36-bit space by $K$, of size $2^{23}$. Write $d(t)$ for the minimum weight in translate $t$. The distance between two complete translates $x,y$ is $d(x+y)$, with binary addition throughout. The script reduces the standard coordinate vectors modulo a binary echelon basis of $K$. Starting with zero cost at zero and a sentinel elsewhere, for each reduced coordinate $v$ it simultaneously replaces each cost $d(t)$ by the smaller of $d(t)$ and $1+d(t+v)$. This considers each original coordinate once.

Translate an occupied head's labels to include zero. Exactly 244 nonzero labels remain possible. Join two if their distance is at least ten. The maximal cliques, counting zero in their sizes, are as follows.

| Size | 2 | 4 | 5 | 6 | 12 |
| ---: | ---: | ---: | ---: | ---: | ---: |
| Count | 7 | 6,795 | 1,080 | 60 | 12 |

Let $L$ be the linear map sending each even twelve-bit pattern to its body label, obtained by elimination in QR48. Its kernel consists of zero and the all-ones word. Set $a_i=L(e_i+e_0)$ and $A=\{a_0,\ldots,a_{11}\}$. The enumeration checks that every maximal clique of size at least seven lies in $A+a_i$ for some $i$. Thus a head has size at most twelve, and every **large** head (at least seven translates) is contained in $A+x$ for some quotient label $x$.

## Two perpendicular large heads

Suppose their total size exceeds 16 and their containing sets are $A+x$ and $A+y$. Then
$$
x+y=a_i+a_j \quad\text{for some } i\ne j.
$$

Indeed if $d(x+y)<8$ the same index cannot occur on both sides, giving a total of at most twelve. Among the remaining offsets exclude the 66 displayed possibilities. For each of the other 2,758,330 offsets $t$, the program finds four disjoint pairs of indices with $d(t+a_i+a_j)<8$. Each such pair rules out simultaneous use of left $i$ and right $j$, and also of left $j$ and right $i$. This gives eight disjoint incompatible pairs among 24 positions, proving the bound of 16. The greedy search keeps every unresolved offset for the next order and verifies that none remain.

## Combining the axes

We prove the bound $16k+8$ by induction up to $k=4$. For one axis it follows from the one-head bound. Suppose a larger arrangement exists. Every pair of heads has total size greater than 16.

* For opposite heads, remove their axis and apply induction.
* For perpendicular heads, remove both and treat their two remaining partners as an opposite pair. This relaxes their required distance from eight to six and leaves all other constraints unchanged. Induction again applies.

At most one head can therefore have size at most six. For each large head choose its containing $A+x$. All these centers $x$ must differ because coincident centers allow only twelve translates in total. Order the first $k$ heads one per axis, then their opposites in matching order. Put the small head last if present, and omit it for the enumeration.

Translate the first center to zero. The second is the image under $L$ of a weight-two mask. By symmetry of the mask enumeration we may use the mask 3. Every center except the first one's opposite has a representative of weight at most two, by perpendicularity to the first. Its opposite is perpendicular to the second, so it has a representative of weight at most four. The XOR of two representatives has weight at most eight, so it cannot be the weight-ten complement of a weight-two word. Thus every required perpendicular pair of centers differs in exactly two bits.

The recursion in `capacities` appends every distinct mask at distance two from all prior centers except its opposite. The translates in the union are counted by taking all single-bit neighbors of the masks and identifying complements. This drops the common $e_0$ in the definition of $a_i$, which preserves equalities. Counting a union is valid even for opposite heads because no translate can be shared.

| Axes | Maximum union, all large | Maximum union, one omitted | Including up to six omitted translates |
| ---: | ---: | ---: | ---: |
| 2 | 40 | 32 | 38 |
| 3 | 56 | 48 | 54 |
| 4 | 72 | 64 | 70 |

This contradicts the assumed larger arrangement. For attainment use centers $e_i$ and $e_i+e_0+e_1+e_2+e_3$ for $0\le i<k$. Assign each of their single-bit neighbors to the first center that claims it. The function `attain` checks the resulting sizes and all required distances using the quotient table.

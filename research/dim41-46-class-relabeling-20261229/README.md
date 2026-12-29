# Relabeling whole P48n families in 41–46 dimensions

Can a single change of classes across an entire configuration increase its population? For the six [rank-40 lists](../../verifications/improved/dim41-46-p48-heads/) tested here, the best population is already attained. The restriction is to simultaneous E8 Weyl relabelings of the complete families, with every radius, multiplicity and head held fixed.

| Dimension | Input | Minimum body count | Maximum body count |
| ---: | --- | ---: | ---: |
| 41 | candidate_41 | 1,460,034 | 1,460,034 |
| 42 | candidate_42 | 1,991,439 | 1,991,439 |
| 43 | weyl43/configuration_43 | 2,912,730 | 2,916,330 |
| 44 | candidate_44 | 4,939,281 | 4,939,281 |
| 45 | candidate_45 | 7,650,585 | 7,650,585 |
| 46 | candidate_46 | 13,387,770 | 13,387,770 |

These are intermediate family counts. They exclude pure heads, the individual short vectors fitted in 43D and later exchanges. The 46D list has 27 additional pure heads, giving the unchanged bound of 13,387,797. The results leave open all changes of the families or geometry. They have no bearing on the unrestricted upper bounds.

Run `python check.py` here with Python 3.10+, NumPy and SymPy. The calculation uses the [stored population table and class geometry](../../verifications/improved/dim41-46-p48-heads/data/) and inherits the [body population formulas](../../verifications/improved/dim41-46-p48-heads/weyl43/population_note.txt). It needs no enumeration of the full point sets.

## An integer test for an invariant population

The eight reflections in the simple roots act linearly on ternary class coordinates. Each preserves the tabulated minimum $\mu$. Thus they preserve the sufficient pair tests based on $\mu$ of class differences. A global relabeling can nevertheless change individual family sizes.

Write $r$ for three times the squared body norm. The only variable populations are $t_i$ at $r=10$ and $116235-40t_i$ at $r=16$. The nonzero values of $t$ occur on the classes with $\mu=32$, in 960 opposite pairs with equal populations. Index by these pairs and write $c_i$ for the number of occurrences at 10 minus forty times the number at 16, counting both signs. The variable term of the population is $c^T P t$ for a permutation $P$ of the pairs.

For representatives $x,y$ put

$$A_{xy}=[\mu(x-y)=8]+[\mu(x+y)=8].$$

This symmetric matrix commutes with every permitted permutation. Center $t$ and $c$ by subtracting their respective means, and call the results $t_0,c_0$. Multiplication by 960 clears denominators. The replay verifies $At_0=-12t_0$. For 41, 42, 44, 45 and 46 it also verifies $A(A-24I)c_0=0$. Consequently

$$432 c_0^T P t_0 = c_0^T A(A-24I) P t_0 = 0.$$

Only the means contribute. This gives a quick test for future family lists before searching over permutations.

## The exceptional 43D list

There are twelve occurrences at 16 and none at 10. The certificate minimizes their sum of $t_i$ at 147. The largest sum is 237. The difference costs $40(237-147)=3600$ points.

[check.py](check.py) forms the permutation group on pairs using the eight reflections. A stabilizer chain gives exactly 348,364,800 permutations. The program splits the chain, acts on the twelve indices with one part and tabulates the population values under the other. Equal index multisets are combined with multiplicity. The histogram accounts for every element, with 24,192 attaining the maximum population. This tests the complete-family part of [the earlier construction](../../verifications/improved/dim41-46-p48-heads/weyl43/). Each change to individual vectors would require separate checks.

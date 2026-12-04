# Two exact gates on dense-layer extensions in 40D

These checks exclude two specific ways of extending a binary dense layer. They do not prove an upper bound on the 40D kissing number.

## Carder’s QR48 projection cannot take another binary direction

Use the dense layer in [Carder’s 1,139,175-point archive](../carder/). Before the central exchange it is the union of nine cosets of the [40,16] shortening kernel. The cosets correspond to the marked eight-bit prefixes of weight zero or one in the extended QR48 code. Over the entire binary length-40 cube, the distance to this union has **covering radius nine**. The number of quotient classes at distances zero through nine is

    9  360  7020  88920  822510  4637690  8661332  2557961  1386  28

A binary sign vector needs Hamming distance at least ten from every retained binary direction. As a result, the only way an additional binary vector could pass after removing the all-plus word is if its only distance-at-most-nine neighbor was the deleted word itself. In that case the vector is a word of weight at most nine. It then conflicts with one of the retained daughters. If it has a minus sign, choose the daughter whose exceptional coordinate is at that sign. The resulting raw dot product is at least \(23+a\), where \(a=\sqrt{41}-2>4\) is the absolute exceptional coefficient. The angle threshold is \(\sqrt{10(84-4\sqrt{41})}<25\). The all-plus word itself conflicts with every daughter.

## The Grassl 36-bit carrier permits at most eight full banks with four head coordinates

The binary [36,16,10] carrier used in the [39D orthoplex construction](../../verifications/improved/dim39-binary-orthoplex-cosets-834460/) has covering radius **eight**, with quotient counts

    1  36  630  7140  58905  299858  462971  217254  1781

Take arbitrary cosets of this particular carrier, with body coordinates of magnitude one and arbitrary constant real head vectors in four additional coordinates. Within each full bank there is a body pair at distance ten. Its angle requires the squared head length to be at most four. Between any two cosets there is a body pair at distance at most eight, so its body dot product is at least 20. The mixed angular threshold is at most 20, hence different nonzero heads must have nonpositive dot products. A zero head cannot coexist with another bank because it lowers that mixed threshold strictly below 20. Two copies of the same coset cannot coexist, even with opposite heads, because an equal body gives product 36 before adding a head product of at least −4.

The orthoplex bound in four head dimensions gives at most eight banks, or 524,288 dense points. In particular swapping in 24-cell head labels on this carrier does not yield a ninth full bank. This does not cover nonuniform body amplitudes, partial cosets, or a different binary carrier.

## Replay

The program reconstructs both quotient spaces and computes distances by allowing each body coordinate flip in turn. Flipping coordinate \(j\) adds its syndrome column \(c_j\), so the update is \(d'(s)=\min(d(s),1+d(s\oplus c_j))\). The initial zero distances are the selected coset syndromes, and the final histogram enumerates the whole quotient.

```sh
c++ -O3 -std=c++20 verify.cpp -o /tmp/kissing-dense-gates40
/tmp/kissing-dense-gates40
```

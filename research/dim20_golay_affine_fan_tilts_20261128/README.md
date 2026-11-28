# A 2,304-direction punctured Golay layer in 20 dimensions

This is a new dense-layer deformation of the [Cohn–Li 19,448-point construction, §2](https://arxiv.org/html/2411.04916v3), **not a new lower bound on the 20D kissing number**. The deformed full configuration described here has 18,424 points. Its purpose is to expose an interface where a different sparse construction could turn a proven gain of 256 dense directions into a full gain.

Puncture the four specified coordinates of the extended Golay code. The five original octads containing the omitted coordinates leave five disjoint tetrads in the retained 20 coordinates. Their span splits the punctured words into 128 alternating five-cubes. The old dense stock chooses one parity from each cube (2,048 words).

In each cube choose two previously excluded words four steps apart and include both at uniform sign amplitude 1. Each added center has five old neighbors at one tetrad flip. The two neighbor sets are disjoint. For each such neighbor, keep its signs but use amplitude 4 on its unique flipped tetrad and 3 elsewhere. All other old dense words stay at amplitude 1. The squared norms are 20 and 208 respectively. Normalize every vector by its own norm.

## Exact geometry and interface cost

A nonzero punctured word has weight at least four. The only weight-four words are the five tetrads. Every weight-five word has one coordinate in each tetrad: it lifts to an octad meeting the omitted four-set in three places, and even intersection with each containing octad forces odd occupancy of each tetrad. Consequently a center and an incident tilted leaf have raw dot 32; a distance-five flat/tilted pair has the same value. Two tilted leaves with the same favorite tetrad have raw dot 104 at distance five, exactly the cap; different favorites give 102. Adequate separation for the remaining pairs is verified by the same integer dot formula, and the checker replays all 2,653,056 dense pairs (9,984 tangent pairs).

Every original signed 8-octad has odd parity on its support, while every dense sign pattern restricts to even parity there, so there is at least one mismatch. A transversal octad meets a favorite tetrad in at most two places. Thus its aligned tilted dot is at most 26, and a single mismatch subtracts at least 6; raw dot 20 is safe at squared norms 208 and 8. The 760 original coordinate roots are also safe, by raw dot at most 16 against a tilted vector. The 120 transversal supports retain all 15,360 signed rays. On the other ten pair-tetrad supports, however, the full canonical deformation excludes all 128 old signs on each. The resulting code size is therefore 2,304 + 15,360 + 760 = 18,424. It would take at least 1,025 additional compatible points in those interfaces (or a different joint arrangement) to beat Cohn–Li’s 19,448.

The attached exact integer checker constructs the literal Golay carrier and the 128 fans, checks the dense pairs and transversal parity/incidences, and recomputes the excluded sparse signs. Run:

    node replay.cjs

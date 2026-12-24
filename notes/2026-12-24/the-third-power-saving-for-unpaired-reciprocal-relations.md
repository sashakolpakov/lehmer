# A third of the log count for unpaired reciprocal relations

## Counting relations without canceling pairs

Take an $n$-bit prime $p$, an element $x$ of order at least $n$ and

~~~math
      A=\sum_{i=0}^{n-1}\{0,x^i\},\quad B=A\setminus\{0\},
               \quad N=|B|,\quad S=\ln|A|.
~~~

Use [retained near-minimizers of vanishing rate](the-affine-minimum-at-logarithmic-precision.md#the-uniform-estimate). In particular $x$ lifts to a nontorsion algebraic unit $\alpha$ of degree $d\to\infty$ and log Mahler measure $H$ with

~~~math
                 d\ln n=o(S),\qquad T=nH+d\ln n\sim S=o(\ln p).
~~~

These lift properties suffice for the upper bound.

For $k\ge3$ and arbitrary signs $`\epsilon_i`$ let $R(\epsilon)$ count ordered tuples of $`y_i\in B`$ with

~~~math
          \sum_{i=1}^k \frac{\epsilon_i}{y_i}=0\bmod p,
      \qquad \frac{\epsilon_i}{y_i}+\frac{\epsilon_j}{y_j}\ne0\bmod p
                       \quad (i\ne j).
~~~

Repetitions are allowed. For $`(k-1)T+d\ln k<\ln p`$ we have

~~~math
        \boxed{\displaystyle
        \ln(1+R(\epsilon))\le \frac{kT}3+
                    O\left(kd\ln S+\frac{kT\ln(2k)}{\ln S}\right).}   \tag{1}
~~~

The estimate saves a third of the exponent $k/2$ of the pairing count when $\ln k=o(\ln S)$. In that range, with signs as evenly split as possible,

~~~math
      N^{\lfloor k/3\rfloor-o(k)}\le R(\epsilon)
                              \le N^{k/3+o(k)} .                        \tag{2}
~~~

For the lower bound use [blocks of three, four and five](constructing-reciprocal-relations-in-the-binary-set.md#a-common-multiplier-for-each-block). In each block there are $N^{1-o(1)}$ choices even after excluding $O(k)$ scalars to avoid earlier entries up to sign. Thus the exponent is sharp for all fixed multiples of three and asymptotically sharp for growing $k$. At fixed $k=4$ the [Cayley cubic bound](constructing-reciprocal-relations-in-the-binary-set.md#counting-four-entries-in-varying-fields) improves the exponent to one. Its proof requires only that no two terms cancel.

The issue in (1) is to account for all exact coincidences at once. In the argument below each level of a prime ideal valuation contributes information when its **first** index is reached. At its **last** index the same level supplies a congruence. Choosing the order to profit from both effects is essential.

## One index at a time

Absorb each sign into the corresponding lifted binary reading, writing $`z_i`$ for the result in the maximal order of $K=\mathbb Q(\alpha)$. Then

~~~math
        \sum_i\frac1{z_i}=0,\qquad z_i+z_j\ne0\ (i\ne j),\qquad
              |\sigma z_i|\le W_\sigma=n\max(1,|\sigma\alpha|)^n.
~~~

Indeed the absolute norm after clearing denominators is at most $`k^d e^{(k-1)T}<p`$ and is divisible by $p$. Reduction identifies binary readings exactly. The sum of the logs of the bounds $`W_\sigma`$ over all embeddings, counting both members of each complex pair, is $T$.

For each prime ideal $\mathfrak p$ let $`v_i`$ be its valuation on $`z_i`$. At level $`t=1,\ldots,\max_i v_i`$ form the index set

~~~math
                         E_{\mathfrak p,t}=\{i:v_i\ge t\}
~~~

with weight $\ln\mathrm N\mathfrak p$, where $\mathrm N$ is absolute norm. Every such set has size at least two by the ultrametric inequality in the reciprocal relation. Keep all levels with multiplicity. Their total weight incident to index $i$ equals

~~~math
                 d_i=\ln|\mathrm N z_i|\le T.
~~~

Fix an order of the indices. Write $`F_i`$ and $`L_i`$ for the total weights of the levels for which $i$ is first and last, respectively.

We describe the tuple in this order. As each element is specified, record every as yet unknown level at that element, including its full index set. Before $`z_i`$ is chosen, the weight of the levels already recorded at $i$ is $`d_i-F_i`$. Every level with $i$ last is already recorded.

**Congruence.** All possible choices at this step lie in one coset of a known ideal of log norm $`d_i-F_i+L_i`$. For each prime ideal, the number of its already recorded levels containing $i$ gives a lower bound on $`v_i`$. Hence this much divisibility holds for differences of two choices. If $i$ is last on any of its levels, let $t$ be the least such level for this prime ideal. Every subsequent element has valuation at most $t-1$. The current $`v_i`$ is known exactly. Indeed all levels at this prime up to the largest previously seen valuation are recorded, and $`v_i`$ cannot exceed that largest valuation because it would be a unique maximum. Thus $`v_i-t+1`$ is the number of levels for this prime on which $i$ is last. Subtracting the reciprocal equations of two completions gives

~~~math
      v_{\mathfrak p}(1/z_i-1/z_i')\ge -(t-1),\qquad
      v_{\mathfrak p}(z_i-z_i')\ge v_i+(v_i-t+1).
~~~

This proves the extra $`L_i`$ in the modulus, independently at every prime.

Record first the integer parts of all $`\ln|\sigma z_i|`$. This costs $O(kd\ln S)$ in log count since each log is between $-T$ and $T$. Within those bins the log product of upper radii at index $i$ is at most $`d_i+d`$. For an ideal of log norm $M$, nonzero differences in it have absolute norm at least $e^M$. After dividing by the radii, distinct candidates in one coset therefore have maximum-norm distance at least $`\exp((M-d_i-d)/d)`$. Packing in real dimension $d$ gives the following upper bound on the log number of choices for $`z_i`$ conditional on the earlier data,

~~~math
                      (F_i-L_i)_++O(d).                              \tag{3}
~~~

The preceding data and the bins determine this upper bound up to the displayed error, even though the new levels are still to be recorded.

## The cost of describing the levels

All levels at a small prime ideal can be specified in advance by the $k$ valuations. If $d\ge\sqrt S$, call primes of norm at most $\sqrt d$ small. There are $O(d)$ by the [Vandermonde estimate (2)](../2026-12-16/products-after-arbitrary-translations-of-ordinary-binary-sums.md#small-prime-ideals-in-the-field-generated-by-a-unit). If $`d<\sqrt S`$, use the cutoff $S^{1/4}$. In this case there are at most $d S^{1/4}\le S^{3/4}$ since a rational prime has at most $d$ prime ideals above it. Each valuation is $O(S)$. Thus the log count for these records is

~~~math
                O(kd\ln S+k S^{3/4}\ln S).
~~~

In (3) continue to use only the levels visited by an earlier index, ignoring any further advance information.

All remaining primes have log norm at least $(\ln S)/4$. Their total number of incidences, counting all levels separately, is at most $4kT/\ln S$. When $`z_i`$ is specified, its principal ideal gives the list of primes and valuations there. Thus the new levels are known by their prime and level number. To specify their index sets it suffices to record the lists of indices with separators, at cost $O(\ln(2k))$ per incidence. These lists can be recorded in a single string first and then read in order as the elements are specified. Their total cost is

~~~math
                 O\left(\frac{kT\ln(2k)}{\ln S}\right).
~~~

Recording the order itself costs at most $k\ln k$. These records and the bins all fit the error in (1).

It remains to show that for every tuple there is an order such that

~~~math
                   \sum_i(F_i-L_i)_+\le kT/3+O(kd).                   \tag{4}
~~~

Indeed fix one good order for each tuple. For any fixed records, the number of possible completions is bounded by the largest product of branching counts along a path of the resulting tree. This follows by choosing at each step a child with the largest number of completions. The records and the earlier entries determine the previously encountered levels along that path. Hence (3) and (4) prove (1).

## Averaging the order

For $r\ge2$ let $`W_r`$ be the total weight of the levels of size $r$, and put $`u_i=T-d_i\ge0`$. Then

~~~math
                 \sum_r rW_r=\sum_i d_i=kT-\sum_i u_i .
~~~

Choose an order uniformly at random. The cost in (4) equals

~~~math
                     \sum_r W_r-\sum_i\min(F_i,L_i).
~~~

We lower bound the expected saving at one index $i$. Write $`w_{ij}`$ for the weight of the levels whose full set is $`\{i,j\}`$, and $`w_i=\sum_{j\ne i}w_{ij}`$.

If all $`w_{ij}\le w_i/2`$, the pair levels alone save at least $`w_i/6`$ in expectation. This is immediate for $`w_i=0`$. Otherwise the expected minimum of the pair weights going forward and backward is concave in the incident weights. Under the given cap, with total fixed, every extreme point has just two weights $`w_i/2`$, since two strictly intermediate weights could be perturbed in opposite directions. At such a point the middle position among the three indices has probability $1/3$, giving the bound.

Suppose instead $`m=w_{ij}>w_i/2`$ and put $`r=w_i-m`$. The reciprocal equation and exclusion of a canceling pair imply

~~~math
       m+\sum_{E\ni i,j}w(E)\le \ln|\mathrm N(z_i+z_j)|
                                            \le T+d\ln 2 ,             \tag{5}
~~~

where $E$ ranges over levels and $w(E)$ is the weight of one level. The shared levels count the common ideal divisor. At a prime with levels consisting of just $i,j$, these two valuations are the common maximum $a$ and the largest of the others is $`b<a`$. The reciprocal equation forces $`z_i+z_j`$ to be divisible by the prime ideal to exponent at least $2a-b$, contributing $a-b$ levels beyond the common divisor. This proves (5). Rearranging it gives

~~~math
       m-r\le u_i+d\ln 2+
                         \sum_{\substack{E\ni i,\ j\notin E\\|E|\ge3}} w(E).
                                                                         \tag{6}
~~~

Count weights on the side opposite this largest pair. If $i$ comes before $j$, count terms in $`L_i`$ and otherwise count terms in $`F_i`$. Each other pair contributes with probability $1/3$. Also select up to $m-r$ total weight from the higher levels in (6), using partial weights if necessary and taking all available weight up to that cap. This choice is made independently of the order. The counted weight never exceeds $m$, so it is a lower bound for $`\min(F_i,L_i)`$. A selected level of size $l$ contributes with probability $2/(l(l+1))$. Indeed the $l-1$ other members must all come before $i$ with $j$ after, or all after $i$ with $j$ before. At $l=3$ this is $1/6$.

By (6) the selected weight is at least $`m-r-u_i-d\ln 2`$. Since $`r/3+(m-r)/6=w_i/6`$, we obtain in both cases

~~~math
       \mathbb E\min(F_i,L_i)\ge
           \frac{w_i-u_i-d\ln2}{6}
              -\sum_{\substack{E\ni i\\|E|\ge4}}
                      \left(\frac16-\frac2{|E|(|E|+1)}\right)w(E).
~~~

Sum over the indices. For $l\ge4$,

~~~math
                       l\left(\frac16-\frac2{l(l+1)}\right)
                                     \le\frac{l-3}3 .
~~~

Thus the total expected saving is at least

~~~math
      \frac{W_2}3-\frac{\sum_i u_i+kd\ln 2}{6}
                  -\sum_{l\ge4}\frac{l-3}3 W_l
              \ \ge\ \sum_r W_r-\frac{kT}3-\frac{kd\ln2}6.
~~~

This proves (4).

## A sharp error after removing identical multisets

For any subset $C\subseteq B$ containing no opposite pair, fix $h\ge2$ and count solutions of

~~~math
          \sum_{i=1}^h\frac1{a_i}=\sum_{i=1}^h\frac1{b_i}\bmod p,
                       \qquad a_i,b_i\in C .
~~~

The number whose two multisets differ is at most

~~~math
                              N^{h-1+o(1)} .                           \tag{7}
~~~

Cancel common entries. If $2l$ entries remain, then $l\ge2$ and there are at most $`O_h(N^{h-l})`$ choices of the canceled pairs and their positions. For $l\ge3$, (1) costs at most $N^{2l/3+o(1)}\le N^{l-1+o(1)}$. For $l=2$ use the four-entry bound in (2)'s discussion, which gives $N^{1+o(1)}$. Thus the total number including equal multisets is $`h!|C|^h+O(N^{h-1+o(1)})`$, since repetitions change the diagonal count by $`O_h(N^{h-1})`$.

The exponent in (7) is attained for some $C$ of size at least $N/2$. Keep each unpaired element of $B$, and choose one of each opposite pair independently and uniformly. At least a fraction $1/16$ of the [constructed four-entry solutions](constructing-reciprocal-relations-in-the-binary-set.md#a-common-multiplier-for-each-block) survive in expectation, since their entries are distinct up to sign. Choose an outcome attaining at least that many. Append the same ordered $h-2$ entries to each side, preserving the multiset inequality.

In particular the count in (7) for some fixed $h$ would have to exceed $N^{h-1+\epsilon}$ for a fixed $\epsilon>0$ on all sufficiently late exact dyadic minimizers if uniform exponential growth holds, taking a set $C$ of size at least $N/2$. Indeed Cauchy–Schwarz gives the lower bound $`|C|^{2h}/p`$ before removing at most $`h!|C|^h`$ diagonal solutions, and $h$ can then be chosen with $N^h/p\to\infty$. Conversely such an excess for any permitted $C$ would rule out [retained dyadic minima of vanishing rate](../2026-12-23/an-upper-bound-on-doubling-at-the-retained-lengths.md#the-bounds). The excess beyond (7) is unproved.

## A test using only distinct entries and unit coefficients

At each sufficiently large dyadic bit length take just one input minimizing the ordinary binary count. Take a subset $C\subseteq B$ of size at least $N/2$ containing no opposite pair. One can fix any rule for breaking ties and orienting pairs.

Uniform exponential growth is equivalent to the following statement. For some fixed integer $h\ge2$ and fixed $\eta>0$ there are at least

~~~math
                         \boxed{N^{2h/3+\eta}}                       \tag{8}
~~~

ordered solutions on $C$ of

~~~math
               1/y_1+\cdots+1/y_h=1/y_{h+1}+\cdots+1/y_{2h}
~~~

at every sufficiently large such length, with **all entries distinct and no proper nonempty vanishing subsum** after moving everything to the left. The same equivalence holds if only distinctness is imposed. In particular no search over variable numerators is needed. We have not proved the lower bound (8).

For the forward implication put $`M=|C|`$ and take $h$ large enough that $M^h/p\to\infty$ under uniform growth, with a power saving. Write

~~~math
           F(t)=\sum_{y\in C}e^{2\pi\mathrm i [t y^{-1}]_p/p},\qquad
           J_a=p^{-1}\sum_{t\in\mathbb F_p}|F(t)|^a ,
~~~

where the phase uses the residue $t y^{-1}$ divided by $p$. Then $`J_2=M`$ and $`J_{2h}`$ is the unrestricted count, at least $M^{2h}/p$. A specified repeated pair costs at most $`M J_{2h-2}`$ solutions. Indeed its joint exponential sum is $M$ for opposite signs and has modulus at most $M$ for equal signs. A specified vanishing subsum of size $a$ costs at most $`J_a J_{2h-a}`$ by splitting the equation. Sizes one and $2h-1$ are impossible. For $2\le a\le 2h-2$, Hölder interpolation between moments $2$ and $2h$ gives

~~~math
          J_a J_{2h-a}\le J_{2h}
                      \left(\frac{M^h}{J_{2h}}\right)^{1/(h-1)}
                     =o(J_{2h}).
~~~

This includes the repeated-pair bound at $a=2$. Thus $`(1-o(1))J_{2h}`$ solutions meet both restrictions, more than required in (8) for a suitable $\eta$.

In the other direction, under failure the retained dyadic minima of vanishing rate occur arbitrarily late. Distinct entries in $C$ exclude all canceling pairs, so (1) with $k=2h$ contradicts (8).

# What one ordinary word reveals through its sparse switches

Fix a width $m$, an ordinary prime-cycle mark $x$ and the evaluation $S_x(W)=\sum_{i<m}W_i x^i$ on a fair binary word. Write $K$ for the support size and $E=\log K$. All the switches below start from **the same sampled word** $W$. A switch changes the bits on a set, preserves the original endpoint, and has size equal to the number of changed bits. Its signed polynomial is $\sum_i (W_i'-W_i)T^i$. We allow the unchanged word when taking probabilities.

Let $t\le m$. If $t/(E+u)\to\infty$ and $E+u\ge1$, then with probability at least $1-e^{-u}$, the gcd of the signed polynomials of all nonempty switches of size at most $t$, after stripping initial monomials, has degree at most
```math
               (2+o(1))\frac{E+u}{\log(t/(E+u))}.                    \tag{1}
```
This holds simultaneously over the rationals and **every** prime coefficient field of size at least $\sqrt t$. It includes repeated factors. In particular, at an original prime $p\ge\sqrt t$, the whole list of secondary geometric marks preserving these switches, with algebraic multiplicities, obeys (1). No independent second word or fixed host polynomial is needed. If $u\to\infty$, the assertion holds for a proportion tending to one of all ordinary base words.

## The probability of a sparse return at a prescribed input

Flip each bit of $W$ independently with probability $0<\delta\le1/2$, obtaining $W'$. Let $\theta(W)$ be the probability of the same source endpoint, conditional on $W$. The following exact inequality applies to every function on a fair cube:
```math
                          \mathbb E\,\theta(W)^{-1}\le K.                  \tag{2}
```
Indeed the bit-noise kernel $T$ factors as $S^2$ with $S$ a symmetric Markov kernel: use independent bit flips of rate $(1-\sqrt{1-2\delta})/2$ twice. For the indicator $f$ of an occupied fiber, convexity of the reciprocal gives $1/(Tf)\le S(1/(Sf))$. All the entries of $Sf$ are positive. Integrating against $f$ and transferring $S$ to the other factor gives $\int f/(Tf)\le1$. Summing over the fibers proves (2). The proof also gives a bound at **each fixed source endpoint** $y$: if $p_y$ is its fair-word probability, then $\mathbb E[1/\theta(W)\mid S_x(W)=y]\le1/p_y$. Thus (1), (3), and (4) all hold for a word sampled from that fiber, with the same failure probability and with $E$ replaced by $-\log p_y$.

Set $L=E+u$, $\delta=t/(2m)$ and $e_t=\Pr(\mathrm{Bin}(m,\delta)>t)$. Then $e_t\le\exp[-(\log2-1/2)t]$. Outside an event of probability at most $e^{-u}$, the conditional probability of **both** a source return and at most $t$ flips is at least
```math
                        b= e^{-L}-e_t .                                   \tag{3}
```
When $t/L\to\infty$, this lower bound is at least $e^{-L}/2$ eventually. The unchanged word costs $(1-\delta)^m\le e^{-t/2}$, so there is an actual nonempty switch.

## All geometric responses on the same returning words

Let $G$ be any polynomial of degree $1\le D\le m$ over a prime field of size $p'$, with nonzero constant coefficient. The coefficient field may differ from the source. The polynomial may be chosen after seeing $W$. Put $J=\lfloor m/D\rfloor$ and
```math
 A_{p',J}=\frac1{p'}\sum_{h=0}^{p'-1}
        |1-\delta+\delta e^{2\pi i h/p'}|^J .
```
At each word satisfying (3) with $b>0$, condition on the two events in (3). At every prescribed residue $a$,
```math
 \Pr\!\left[\sum_{i\lt m}(W'_i-W_i)T^i=a\pmod G\ \middle|\ W,
         \ S_x(W')=S_x(W),\ |W'-W|_0\le t\right]
                  \le b^{-1} A_{p',J}^{\,D}.                              \tag{4}
```
The unconditioned flip law at fixed $W$ is independent over the sites, with deterministic signs $1-2W_i$. In the additive vector space of the quotient by $G$, every $D$ consecutive powers is a basis: the first powers are a basis and multiplication by $T$ is invertible. Fourier inversion bounds the probability of each residue by the average absolute value of its characteristic function. Discard an incomplete final block and use Hölder with the $J$ complete blocks. On each basis, a uniformly random character has independent uniform scalar coordinates. Taking absolute values removes every orientation sign. The resulting bound is $A_{p',J}^D$. Dividing by the lower probability $b$ proves (4).

For $G$ the gcd of the local switch list, all responses in (4) vanish. For a gcd over the rationals, normalize its leading coefficient to one. It divides a monic integral signed host with constant coefficient $\pm1$ after stripping its monomial, so the normalized gcd is integral with constant coefficient $\pm1$ and reduces in the same degree at every prime. It remains a common divisor of the reductions.

The scalar factor obeys absolute bounds
```math
 A_{p',J}\le e^{-c\min(1,\delta J)},\qquad
 A_{p',J}\le \frac1{p'}+\frac{C}{\sqrt{\delta J}} .
```
Indeed the integrand is at most $`\exp(-c\delta J\|h/p'\|^2)`$ from the identity for the squared modulus. A fixed fraction of the phases stay at distance at least $1/6$ from an integer; the second estimate follows by summing the Gaussian along the two halves of the scalar grid. Since $\delta J\ge t/(4D)$, the first bound and (3)–(4) force $D=o(t)$ when $t/L\to\infty$. For $p'\ge\sqrt t$, the second then gives
```math
             D\big(\tfrac12\log(t/D)-O(1)\big)\le L+O(1).
```
Consequently $D=O(L)$ and substituting this back gives (1) whenever $L\to\infty$. If $L$ stays bounded along a subsequence the same inequality forces $D=0$ eventually. This also covers a constant gcd. For a family of positive words at a prime, (1) therefore tests whole candidate root sets at their native multiplicities, even when the tests are restricted to switches from one actual orientation. The result does not give a uniform positive support exponent.

Equation (4) is robust to keeping only a fraction of the switches under the specified conditional law. If one residue retains a conditional fraction at least $e^{-v}$ and $t/(L+v)\to\infty$, replace $L$ in (1) by $L+v$ to bound the degree of its tested modulus (for $p'\ge\sqrt t$). For example one can simultaneously read the changed word at $D$ distinct powers of the actual multiplier by taking $G$ as the product of the corresponding linear factors. If $D$ is comparable to $t$ and the order supplies that many distinct readings, (4) bounds every joint atom by $\exp[-c t+L+O(1)]$. Thus even one typical source word admits exponentially many joint responses in the allowed switch radius when $L=o(t)$.

## Primitive integer directions from the same word

There is also a bound for arbitrary sitewise digit multipliers, without requiring a geometric progression. Fix any reading order before sampling $W$. Call a site forced at radius $t$ if no source-preserving switch from $W$ on at most $t$ sites first changes that site. If $f_t(W)$ counts these sites, then
```math
       \mathbb E_W\,2^{(t/m)f_t(W)}
         \le \mathbb E_{|I|=t}|S_x(\{0,1\}^I)|\le K.                      \tag{5}
```
On a fixed uniform $t$-site face $I$, with the outside bits frozen, every globally forced site in $I$ is also forced on the path in the tree of its face endpoint, with the order restricted to $I$. On the tree of any one fiber, choosing each of two available branches fairly and taking singleton branches with certainty gives total leaf probability one. Consequently the fair expectation of $2$ to the number of these forced choices equals the number of attained face endpoints. Jensen in $I$ proves (5), since its mean number of globally forced sites is $t f_t(W)/m$. [Full-width forced-bit identity](how-many-primitive-carry-directions-one-ordinary-word-exhibits-at-its-cuts.md)

With probability at least $1-e^{-u}$ at most $m(E+u)/(t\log2)$ sites are forced. For every other site choose one of the allowed moves with first change there. Each pivot is $\pm1$, and the rows and pivot columns give a triangular minor of determinant $\pm1$. These actual sparse moves generate a primitive direct summand of rank at least $m-m(E+u)/(t\log2)$, simultaneously over every coefficient field. In particular the scalar responses of these moves determine all but at most $m(E+u)/(t\log2)$ independent linear parameters of **any** unknown multiplier at the individual positions, provided the source weights are nonzero in the observation field.

The pivot conclusion also holds in each fixed original fiber, with $E$ replaced by $-\log p_y$. For fixed $I$ and outside bits for which $y$ is possible, the conditional expectation of $2$ to the face forced count equals the reciprocal of that section’s relative size. Averaging over outside bits conditional on $y$ cancels that section size. This leaves at most $1/p_y$, as the total unconditioned mass of feasible outside assignments is at most one. The same Jensen argument applies.

A primitive switch is one with no nonempty proper zero signed subchange. On the sites of $W$, make every primitive switch of size at most $t$ a hyperedge. Its connected components describe exactly the binary sign changes of the site multipliers that preserve all these moves at an odd prime: on each primitive support a two-color reweighting preserves zero exactly if all its sites have the same color, by injectivity of doubling and minimality. Any allowed move splits into disjoint primitive moves with its original signs. A scalar multiplier constant on components annihilates every move, so the component indicators give independent directions in the annihilator after rescaling by the nonzero source weights. Thus (5) bounds the number of components as well. If $E=o(t)$, one typical ordinary word has only $o(m)$ independent invisible sign choices, even with the probes confined to its own sparse compatible changes. [Primitive switches across a full fiber](the-period-of-primitive-binary-switches-at-a-reciprocal-unit.md)

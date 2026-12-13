# Simultaneous binary cubes on prescribed even residue classes

Let $p$ be prime, $a=\lfloor\log_2\lceil\log_2p\rceil\rfloor$, and let $x$ have order at least $\lceil\log_2p\rceil$. For $a\ge4$ put $\ell=\lfloor a/4\rfloor$, $m=2\ell$, $N=4\ell$, and $t=\max(2,\lfloor49N/50\rfloor)$. Write $\Sigma_j(v)$ for ordinary subset sums on the first $j$ powers starting at one. Put
```math
 A=\Sigma_\ell(x^4),\qquad D=A-A,\qquad B=\Sigma_m(x^2)=A+x^2A .
```
Call a pair $u,v$ of nonzero signed sums on the first $t$ consecutive powers *realized* if there is $w\ne0$ with $wu\in D$ and $wv\in x^2D$. This says that two pairs of binary words can realize the required changes on their prescribed disjoint classes. In particular, some $b\in B$ has
```math
                 b,\quad b+wu,\quad b+wv,\quad b+w(u+v)\in B
```
with the two word changes applicable independently. Coincidences between corners are allowed when the directions themselves require them.

Consider the alternative $|B|^5\ge2^m$ or **some pair is unrepresented**. It holds at every eligible input with $4\le a\le2563$. The following universal assertions are equivalent.

1. The alternative holds at every eligible input of width at least four.
2. At all sufficiently large primes in a set of relative density one it holds for every $x$ of odd squarefree order above $\sqrt p$.
3. Every nontorsion algebraic unit $\alpha$ with $\mathbb Q(\alpha)=\mathbb Q(\alpha^4)$ satisfies $G(\alpha^2)\ge(\ln2)/5$, where $G(z)=\inf_{j\ge1}j^{-1}\ln|\Sigma_j(z)|$.

These three assertions remain open. By normalization preserving measure and generating the field at all positive powers, item 3 would imply $M\ge2^{1/10}$ for all nontorsion algebraic units. The existence of *some* single working base $b>1$ in $|B|\ge b^m$ in this test is equivalent to a uniform positive fraction of original positions with distinct subset sums. The bound $|B|^5\ge2^m$ specifies a particular base. [Field normalization](a-single-sumset-test-on-the-residue-classes-of-the-original-powers.md#why-a-fixed-number-of-residue-classes-suffices) · [Support rate and positive-fraction equivalence](which-short-word-slopes-must-occur-on-the-even-positions.md#the-rate-margin-and-finite-range)

## Transferring one pair and realizing every pair

If the finite alternative fails, the pair $(1,x)$ is realized. Thus $xd_0=x^2d_1$ for nonzero $d_0,d_1\in D$, giving $d_0=xd_1$. This is an equality of two signed words with disjoint exponent classes zero and one modulo four. It is therefore a binary collision on the original prefix, and lifts to a nontorsion unit $\alpha$ with the same binary equality partition. Since $d_1$ remains nonzero, the equality gives $\mathbb Q(\alpha)=\mathbb Q(\alpha^4)$. The ordinary even sum count lifts as well and gives $G(\alpha^2)<(\ln2)/5$. Thus item 3 implies item 1. [Exact lifting on the prime schedule](a-sparse-signed-span-for-every-power-when-the-weighted-rank-is-small.md#transfer-at-every-prime-for-the-prescribed-short-prefix)

Conversely take a source violating item 3 and set $H=\ln M(\alpha)$. For $s_0=2\ln(289/250)$ the finite theta inequality gives $G(z)\ge A_2(\ln M(z))$ with $A_2$ increasing, concave, $A_2(0)=0$, and $A_2(s_0)>99s_0/100$. Hence $A_2(s_0/2)>(\ln2)/5$, since $289^{495}>2^{100}250^{495}$. Field equality gives $\ln M(\alpha^j)=jH$ for $j=2,4$. Therefore $4H<s_0$ and $G(\alpha^4)>0.99(4H)$. The usual lattice fiber bound at $\alpha^4$, applied to the two short words $(\alpha^2 u,v)$, now gives
```math
  \exp\!\left(\ell\big[2G(\alpha^4)-(1+49/50)4H\big]-O_\alpha(\ln(2\ell))\right)
```
common scalars, uniformly in the words. Multiplying each by $\alpha^2$ puts the two differences in $D$ and $\alpha^2 D$ as required. The two extra original positions in $\alpha^2u$ change the logarithmic estimate by $O_\alpha(1)$. The coefficient is positive. The denominator stays below its bound at all sufficiently large widths by submultiplicativity and convergence to $G$. The uniform scalar count survives reduction on the prime schedule, and a positive proportion of the primes in every sufficiently large dyadic interval have a scalar reduction with odd squarefree order above $\sqrt p$. This proves that item 2 implies item 3. Item 1 implies item 2 directly. All these arguments apply to each smaller positive threshold in place of $(\ln2)/5$. [Common scalars for changing tuples, theta margin and prime transfer](which-short-word-slopes-must-occur-on-the-even-positions.md)

Any finite failure therefore gives $M(\alpha)<\sqrt{289/250}$. Such a unit is reciprocal and has primitive degree at least 56. Put $d=\deg(\alpha^2)=\deg\alpha\ge56$. For $m=rd+j$, $0\le j<d$, the one-stream support has size at least $(r+1)^{d-j}(r+2)^j$. Its logarithm per position is nonincreasing in $m/d$. At $m=1280=22\cdot56+48$ the required strict inequality follows from $23^{40}24^{240}>2^{1280}$. Hence every even $m\le1280$ passes at a would-be failure. This proves the claim through $a=2563$. The same proof allows only the pair $(1,x)$ to be tested in this finite range. [Primitive-degree inputs and independent-block proof](which-short-word-slopes-must-occur-on-the-even-positions.md#the-rate-margin-and-finite-range)

## A growing number of independent word changes

Fix an integer $q\ge2$ and a nontorsion unit $\alpha$ with $\mathbb Q(\alpha^{2q})=\mathbb Q(\alpha)$. Set $N=2q\ell$, $0\le\theta<1$, and take any $q$ signed words $c_i$ on the first $\max(2,\lfloor\theta N\rfloor)$ powers, indexed by $0\le i<q$, with at least one nonzero. Put $s=2qH$, $g=G(\alpha^{2q})$, and $D_\ell=\Sigma_\ell(\alpha^{2q})-\Sigma_\ell(\alpha^{2q})$. The number of scalars $w$ with
```math
                         wc_i\in\alpha^{2i}D_\ell\qquad(0\le i\lt q)
```
including zero is at least $\exp(\ell[qg-(q-1+\theta)s]-O_{\alpha,q}(\ln(2\ell)))$. Indeed apply the common-scalar bound to the signed words $\alpha^{2(q-1-i)}c_i$, increasing the permitted span by at most $2(q-1)$. Multiply the resulting scalar by $\alpha^{2(q-1)}$. For each nonzero $w$ choose two words in each designated class realizing the corresponding difference. The $2^q$ independent choices then realize one translate of $`w\{\sum_i e_i c_i:e_i\in\{0,1\}\}`$ inside the even subset sums. If the $c_i$ are dissociated, all $2^q$ corners are distinct. At sufficiently large scalar reduction primes the result holds for all tuples at once with $\ell=\lfloor a/(2q)\rfloor$. [Lattice bound and simultaneous scalar reduction](which-short-word-slopes-must-occur-on-the-even-positions.md#a-common-scalar-for-a-whole-list-of-short-words)

For $\theta=49/50$ the exponent in brackets is at least $s/100$ whenever
```math
                         4qH\ln(1200q)\le1 .
```
Indeed $s\le1/(2\ln(1200q))<1/4$. In the finite theta estimate use $r=\lfloor1/(2s)\rfloor\ge1/(4s)$ and $Y=\pi^2r e^{-2rs}>1/(2s)$. Its Poisson bound gives
```math
  0\le s-A_r(s)\le\frac{2e^{-Y}}{r(1-e^{-3Y})}
                   <12s\, e^{-1/(2s)}\le \frac{s}{100q}.
```
Thus a power-stable source of small $H$ permits $q$ of order $1/(H\ln(1/H))$. The source and $q$ are fixed before sending the width to infinity. [Finite theta estimate with arbitrary integral parameter](measure-and-degree-cutoffs-for-the-six-class-sumset-test.md#upper-bound-at-one-finite-width)

## One finite list of scales for dense binary sums

There is a different cube conclusion when $\beta=\alpha^k$ generates $K=\mathbb Q(\alpha)$ and the set $B_m=\Sigma_m(\beta)$ occupies a fixed positive fraction of its embedding box. Precisely, suppose
```math
          |B_m|\gg_\beta V_m,\qquad V_m=e^{m\ln M(\beta)}(1+m)^{d_0},
```
where $d_0$ counts the unit-circle conjugates including both members of every complex pair. This holds for Pisot bases below two and Salem bases below the plastic number. Fix the number of directions $q\ge1$, a digit bound $h\ge1$, and $0<\delta\le1$. There exist a fixed nonzero $\lambda\in\mathbb Z[\alpha]$ and integers $L,C\ge1$ such that for every sufficiently large $m$, every $E\subseteq B_m$ with $|E|\ge\delta|B_m|$, and every $q$-tuple of signed words $c_i$ through the first $km-C$ consecutive powers, some $1\le j\le L$ gives
```math
  y+j\lambda\sum_{i=1}^q e_i c_i\in E
               \qquad\text{for all }(e_1,\ldots,e_q)\in\{0,\ldots,h\}^q
```
at $\gg_{\alpha,k,q,h,\delta}|B_m|$ different anchors $y$. The same $L$ candidate scales work for every width, tuple and dense subset. In particular every color class of density at least $\delta$ contains the full configuration. This statement concerns corners in the ordinary support. The disjoint positions asserted above use the separate narrower classes. [Source examples and embedding box](projective-height-and-the-number-of-common-scalars-in-a-binary-difference-set.md)

For the proof put $b_\sigma=\max(1,|\sigma\beta|^m)$ at nonneutral embeddings and $b_\sigma=1+m$ at neutral embeddings. The set $B_m$ lies in the order $\mathbb Z[\alpha]$ and the box of radii $C_\beta b_\sigma$ by geometric summation. Enlarging the radii to $(C_\beta+1)b_\sigma$ contains $\le K_0|B_m|$ points of this order for a fixed $K_0$, by counting fundamental cells and using the hypothesis. Choose $L$ from the finite multidimensional Szemerédi theorem so every subset of $[0,L)^q\cap\mathbb Z^q$ of density at least $\delta/(2K_0)$ contains a translate of $`j\{0,\ldots,h\}^q`$ for some integer $1\le j\le L$. [Gowers, combinatorial proof of multidimensional Szemerédi](https://annals.math.princeton.edu/2007/166-3/p07)

One can arrange that
```math
        qL|\sigma(\lambda c_i)|\le b_\sigma
```
simultaneously for all the allowed words. At neutral places $|\sigma c_i|\le km$, so choose $r\ge1$ with $|1-(\sigma\beta)^r|<1/(kqL)$ at all of them by simultaneous approximation on a compact torus. With no neutral places take $r=1$. Put $\lambda=\beta^v(1-\beta^r)$. It is nonzero. At contracting places $|\sigma c_i|\le(1-|\sigma\alpha|)^{-1}$, so taking $v$ sufficiently large achieves the desired inequalities there. At expanding places $|\sigma c_i|\le |\sigma\alpha|^{km-C}/(|\sigma\alpha|-1)$. Finally take $C$ sufficiently large there with $r,v$ fixed. This construction imposes no dependence of $\lambda$ on the width.

For $z$ in the enlarged order box let $E_z$ be those $u\in[0,L)^q\cap\mathbb Z^q$ with $z+\lambda\sum_i u_i c_i\in E$. Summing $|E_z|$ gives exactly $L^q|E|$, since every possible difference between a member of $B_m$ and such a shift is in the enlarged box. At least $\delta|B_m|/2$ choices of $z$ have $|E_z|\ge \delta L^q/(2K_0)$. Choose a grid in each good $E_z$. Among at most $L^{q+1}$ choices of grid origin and step, one pair is used at least $\delta|B_m|/(2L^{q+1})$ times. Those $z$ yield distinct anchors of the required translate. The grid itself is taken in parameter space, so dependencies among the $c_i$ cause no issue. At all sufficiently large reducing primes on the double-logarithmic schedule, each fixed $j\lambda$ remains nonzero and the entire binary support maps injectively by the norm bound for two binary words. Thus every dense modular subset can be pulled back before applying the theorem. The universal positive fraction for unrestricted sources remains open.

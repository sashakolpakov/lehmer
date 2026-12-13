# Ordinary binary products from divisibility in consecutive blocks

Let $\beta$ be a fixed nontorsion algebraic unit, $H=\log M(\beta)>0$, $K=\mathbb Q(\beta)$, $d=[K:\mathbb Q]$ and $O=\mathbb Z[\beta]$. Let $u$ count the embeddings of modulus one, with conjugate pairs counted twice. Write $A_n$ for the distinct ordinary binary sums of the first $n$ powers of $\beta$, $Y_n=|A_n|$, and $P_n$ for the largest number of ordered pairs in $A_n^2$ giving a single nonzero product. Assume that the native support entropy equals $H$,
```math
                        \inf_{m\ge1}\frac{\log Y_m}{m}=H .
```
Then for all sufficiently large $n$ at this source one has
```math
               \log P_n\gg_\beta\frac{n}{\log n\,(1+u\log n)} .
```
The stronger bound $\log P_n\gg_\beta n/\log n$ holds whenever $Y_m\gg_\beta e^{mH}m^u$ at all sufficiently large widths. This includes the hyperbolic case $u=0$ under the support entropy hypothesis. For $2H<\log2$ both bounds transfer to every sufficiently large degree-one reduction at $n=\lfloor\log_2p\rfloor$. Since a single formal product supplies at most $\exp(O(\sqrt n))$ binary factorizations, these estimates force arithmetic coincidences among distinct polynomial products at each covered source. [Formal divisor bound](how-many-ordinary-binary-factorizations-can-be-polynomial-identities.md) · [Exact prime transfer](the-largest-multiplicative-fiber-of-the-ordinary-salem-subset-sums.md)

The entropy assumption holds if the binary attractor on the expanding coordinates has positive Lebesgue measure. Indeed the attractor is covered by its $Y_m$ translates at depth $m$, each of volume $e^{-mH}$ times its volume. The reverse entropy inequality follows from the native embedding box. In particular, if the expanding coordinates have real dimension $r$ and $rH\le\log2$, the cyclic vector of embeddings of one and the Hare–Sidorov interior theorem give the assumption. [Hare and Sidorov, Theorem 1.1](https://arxiv.org/abs/1506.08714) · [The expanding coordinate system](when-overlapping-real-cylinders-have-an-identical-finite-binary-completion.md#algebraic-sources)

For two explicit examples take the reciprocal degree-18 polynomials with first ten coefficients (in descending order)
```math
 (1,1,1,0,0,-1,0,-1,0,-1),\qquad
 (1,1,1,0,-1,-1,-1,0,0,1).
```
The remaining nine coefficients in each row are fixed by reciprocity. The respective expanding counts are 2 and 3 and the neutral counts are 14 and 12. The multiplicative measures are below $121/100$ and $123/100$, respectively. Thus $rH<\log2$ and $2H<\log2$ in both examples, giving $\exp(c_\beta n/(\log n)^2)$ distinct ordered pairs on one product at every sufficiently large prime reduction. An exact rational check verifies irreducibility, counts roots of the trace polynomial in $[-2,2]$ and bounds the remaining moduli by rational root-isolation rectangles. [Mossinghoff's table by expanding root count](https://raw.githubusercontent.com/mossinghoff/Mahler-Measure-Database/main/BestByRootCount_200.txt) · [Exact checks](verify_two_primitive_product_sources.py)

## The uniform distribution on distinct endpoints modulo one divisor

Take a nonzero $b\in O$, set $N=|N_{K/\mathbb Q} b|=[O:bO]$, and work in the additive group $O/bO$. Write $\mu_m$ for the reduction of the uniform distribution on the *distinct* elements of $A_m$. If $wH\ge\log N+C_\beta$ at width $w$, there are constants $0<\kappa_\beta<1$ and $C'_\beta$ independent of $w,b$ such that
```math
 \max_{\chi\ne1}|\widehat\mu_w(\chi)|\le\kappa_\beta,\qquad
 \sum_\chi |\widehat\mu_w(\chi)|^2
 \le C'_\beta\frac{e^{wH}(1+w)^u}{Y_w}.
```

For the first estimate let $P(T)=\sum_{i=0}^d P_iT^i$ be the monic minimal polynomial. Every additive character is given by $`\chi(a)=\exp(2\pi i\mathop{\mathrm{Tr}}(\xi a))`$ for $`\xi\in b^{-1}O^*/O^*`$ with $`O^*`$ the trace dual of $O$. Choose $\delta>0$ with $\delta\sum_i|P_i|<1$ and $\delta<1/4$. Suppose all the first $w$ traces are within $\delta$ of integers, and write $y_j$ for their signed errors after subtracting nearest integers. The recurrence $\sum_iP_i y_{j+i}=0$ holds on every fitting interval because its left side is an integer of modulus below one. Lift the first $d$ errors as $`y_j=\mathop{\mathrm{Tr}}(\xi'\beta^j)`$ with $`\xi'-\xi\in O^*`$, using the trace-dual power basis. The recurrence extends these identities throughout the word. Inverting the fixed trace coordinate map on the first and last $d$ errors shows that $|\sigma\xi'|$ and $|\sigma(\beta^{w-d}\xi')|$ are bounded by $C\delta$ at every place. Thus $|N\xi'|\le C_1e^{-wH}$. For a nontrivial character $\xi'\ne0$ and $`b\xi'\in O^*`$. Multiplying the fixed dual by a fixed integer puts it inside the maximal order, hence $|N\xi'|\ge c_1/N$. The assumed margin $C_\beta$ gives a contradiction. One may enlarge it to ensure $w\ge d$. Some $0\le j<w$ therefore satisfies $|1-\chi(\beta^j)|\ge2\sin(\pi\delta)$.

Let $B$ be the set of endpoints obtained by omitting position $j$. Then $A_w=B\cup(B+\beta^j)$, so $|B|\ge Y_w/2$. If $z$ is the average of $\chi$ on $A_w$, summing the squared differences $|\chi(a+\beta^j)-\chi(a)|^2$ over $a\in B$ gives
```math
 |B|\,|1-\chi(\beta^j)|^2\le4\sum_{a\in A_w}|\chi(a)-z|^2=4Y_w(1-|z|^2).
```
This proves the contraction even if the two translates have large overlap.

For the second estimate the archimedean box of $A_w$ has product of radii $V\ll_\beta e^{wH}(1+w)^u$, with complex radii counted twice. At an expanding place take a constant times $|\sigma\beta|^w$, at a contracting place a constant and at a neutral place $w$. Any coset of $bO$ contains $O_d(1+V/N)$ points in such a box. After scaling the radii to one, two distinct points are separated by at least $(N/V)^{1/d}$ since their difference is in $bO$ and its absolute norm is at least $N$. Euclidean packing proves the bound uniformly in the center and in the individual radii. Finite-group Parseval now gives $\sum_\chi |\widehat\mu_w(\chi)|^2=N\sum_a\mu_w(a)^2\le N\max_a\mu_w(a)$ and the stated estimate.

## Equidistribution after concatenation

Choose an integer $s\ge3$ and put $w=\lfloor n/s\rfloor$, $W=sw$. Independently choose $s$ uniform elements of $A_w$ and concatenate them on consecutive blocks. Since $\beta$ is a unit, the Fourier transform at $\chi$ is the product of the transforms at the characters $a\mapsto\chi(\beta^{jw}a)$, $0\le j<s$, which permute the character group as $\chi$ varies. Use the contraction on $s-2$ blocks and Cauchy–Schwarz with the squared Fourier mass on the other two. The absolute difference between $N$ times the probability of any given residue and one is at most
```math
             C'_\beta\,\kappa_\beta^{s-2}\frac{e^{wH}(1+w)^u}{Y_w}.
```
Take $s=\lceil C_2(1+u\log(n+1))\rceil$ under the entropy hypothesis, or a fixed sufficiently large $s$ under the stronger volume hypothesis. Then $w\to\infty$ and the error is at most $1/2$ simultaneously for every $b$ with $\log N\le wH-C_\beta$.

One consequence concerns ordinary additive coverage itself. For any nonzero principal ideal of norm $N\to\infty$, all its residue classes occur by width $O_\beta(\log N(1+u\log\log N))$. With the stronger volume hypothesis this width is $O_\beta(\log N)$. Indeed one can take $w=\lceil(\log N+C_\beta)/H\rceil$ and then $s$ of size $O_\beta(1+u\log(w+1))$ or constant, respectively. The same proof works for arbitrary integral ideals $I\subseteq O$ of index $N$. For the primal packing bound any nonzero $a\in I$ has $|N a|=[O:aO]\ge[O:I]$. For the dual bound in the escape proof, let $`D O^*\subseteq O_K`$ with $D$ a fixed positive integer. If $`\xi'\in I^*`$, then $`\xi' I\subseteq O^*`$ because $I$ is an ideal. For nonzero $\xi'$, compare covolumes in $D\xi'I\subseteq O_K$ to obtain $|N\xi'|\gg_\beta1/N$. The remainder of the argument uses only invertibility of the unit action modulo the ideal.

For each endpoint there are at most $(C_3(1+w)^u)^{s-1}$ ordered choices of its block values. In a two-part split $a+\beta^{kw}c$ with $a\in A_{kw}$ and $c\in A_w$, the differences $c-c'$ from fixing the endpoint are bounded at every expanding embedding by the word bound for $a-a'$ divided by $|\sigma\beta|^{kw}$. Contracting embeddings are bounded by the word bound for $c-c'$, and neutral embeddings by $2w$. The packing estimate in the order gives at most $C_3(1+w)^u$ possibilities for $c$. Apply this at the last block recursively. The number of nonzero elements of $A_W\cap bO$ is consequently at least
```math
          \frac{Y_w^s}{2N(C_3(1+w)^u)^{s-1}}-1 .
```
The subtraction is negligible uniformly in the allowed range of norms because $Y_w\ge e^{wH}$, $s\ge3$, and $w\gg_\beta n/(1+\log n)$.

## Arbitrary small prime factors at both endpoints

Choose an even $k=2\lfloor wH/(4\log n)\rfloor$. Take $k$ distinct principal prime ideals in the maximal order with norms $O_K(k\log(2k))$, and choose generators $a_i$ with log moduli $(\log |N a_i|)/d+O_K(1)$ at every place by multiplying by units. The prime ideal theorem in the principal class supplies the ideals. Let $D=[O_K:O]$, so $DO_K\subseteq O$. For each half-size subset $I$ put $b_I=D\prod_{i\in I}a_i\in O$. Its norm satisfies $\log |Nb_I|\le wH/2$ eventually, uniformly in $I$. Its logarithms at all places belong to intervals of length $O_\beta(n)$. Group their tuples into boxes of side one and retain the largest family. It has at least $\binom{k}{k/2}/n^{O_\beta(1)}$ members. The complementary tuples also lie in one box since $b_Ib_{I^c}=D^2\prod_i a_i$. The $b_I$ are distinct by ideal factorization. [Prime ideal theorem in strict ray classes, Theorem 2.1](https://www.pollack-math.net/irreddiv-bams.pdf#page=4) · [Unit theorem, Chapter 5](https://www.jmilne.org/math/CourseNotes/ANT.pdf)

For retained $I$ all the sets of possible scalars
```math
             G_I=\{g\in O: g b_I\in A_W,\quad g b_I\ne0\}
```
are contained in one common lattice box $G$. Divide the word radii at each place by the smallest modulus of $b_I$ in its box. The unit-length log intervals give $|G|\ll_\beta 1+e^{WH}(1+W)^u/|Nb_I|$ for every $I$ by packing. There is an analogous common $G'$ for the complementary subsets. The divisibility estimate gives uniformly
```math
              |G_I|/|G|\ge\exp(-O_\beta(s\log(n+1))) .
```
Indeed $Y_w^s\ge e^{WH}$ and $|Nb_I|\le e^{wH/2}$. Choose $g\in G$ and $g'\in G'$ uniformly and independently. The expected number of retained subsets for which $g b_I$ and $g'b_{I^c}$ are both nonzero ordinary endpoints is at least $\exp(k\log2-O_\beta(s\log(n+1)))$. Some fixed pair of scalars therefore attains that count. All the endpoint pairs have the same nonzero product $gg'D^2\prod_i a_i$, and their first endpoints are distinct. The claimed bound follows since $k\gg_\beta n/(s\log n)$ and $s=O_\beta(\log n)$.

For the prime transfer, each nonzero difference of two width-$`n`$ products has absolute norm at most $2^d n^{2d}e^{2(n-1)H}$. This falls below $p$ eventually if $2H<\log2$. The constants here depend on the fixed unit. A positive bound on the coefficient of $n/\log n$ independent of the source remains open.

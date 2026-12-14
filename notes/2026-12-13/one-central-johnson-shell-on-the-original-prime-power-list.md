# One central Johnson shell on the original prime power list

Let $p$ be a prime, let $a=\lfloor\log_2\lceil\log_2p\rceil\rfloor$, and take $x\in\mathbb F_p^\times$ of order at least $\lceil\log_2p\rceil$. Write $n=4\lfloor a/4\rfloor$ and $m=n/4$. For $`S\subseteq\{0,\ldots,n-1\}`$ put $s(S)=\sum_{i\in S}x^i$. Let $Y_j$ count the distinct binary subset sums on the first $j$ positions. On the Johnson layer of $2m$-subsets choose a uniform ordered pair $(A,B)$ with $|A\cap B|=m$. Write $D_n(y)=\Pr[s(A)-s(B)=y]$.

The following two uniform bounds are equivalent, allowing different positive constants. Each is required for every sufficiently large prime and every eligible $x$.

1. $Y_a\ge e^{ca}$ for some $c>0$.
2. $D_n(0)\le e^{-c'n}$ for some $c'>0$.

Moreover the second bound implies $\max_y D_n(y)\le e^{-c''n}$ for some $c''>0$. At any individual prime the exponential upper bound at every target follows directly from the dissociated rank of the even positions, as shown below. Establishing a positive uniform exponent for the zero target remains open. The comparison between a balanced count and ordinary cube collisions for arbitrary abelian lists is already known in these notes. [Earlier fixed-composition comparison](../../research/lehmer-mahler-measure/one-balanced-subset-sum-count-for-the-cube-collision.md)

## The supersaturation theorem in exactly the needed layer

Frankl and Rödl's supersaturation theorem has the following quantifiers. Given $0<\epsilon<1$, for all sufficiently small $\delta>0$ and then all sufficiently large $n$, take a family $\mathcal F$ of $k$-subsets of relative density at least $(1-\delta)^n$. If $\max(0,2k-n)+\epsilon n\le t\le k-\epsilon n$, the fraction of ordered pairs of $k$-sets with intersection $t$ that lie in $\mathcal F\times\mathcal F$ is at least $(1-\epsilon)^n$. [Keevash and Long, *Forbidden vector-valued intersections*, Theorem 1.1](https://people.maths.ox.ac.uk/keevash/papers/fvvi.pdf#page=1) · [Frankl and Rödl, *Forbidden intersections*](https://doi.org/10.1090/S0002-9947-1987-0871675-6)

Take $k=2m$ and $t=m$. One sum fiber on this very layer has relative density at least $1/Y_n$. Given the exponent $c'$ in the second bound, choose $\epsilon<1/4$ with $1-\epsilon>e^{-c'}$ and take its $\delta$. If $Y_n\le(1-\delta)^{-n}$, supersaturation yields $D_n(0)\ge(1-\epsilon)^n>e^{-c'n}$. Thus the claimed shell bound forces $Y_n>(1-\delta)^{-n}$. Truncation costs at most three bits since $Y_n\le Y_a\le8Y_n$ and $n\le a\le n+3$.

## Dissociation bounds every target

Let $R$ be the largest number of original positions on $[0,n)$ whose binary subset sums are all distinct. Take the lexicographically first word of each sum. Any set of sites on which their restrictions realize all patterns is dissociated. Indeed a colliding pair of patterns could be exchanged inside a representative containing the later pattern, preserving its sum and lowering its word. The shattering inequality now yields $Y_n\le\sum_{j=0}^R\binom nj$. In particular, if $Y_n\ge e^{bn}$ and $0<u<1/2$ has binary entropy $-u\ln u-(1-u)\ln(1-u)<b$, then $R>un$. [Elementary proof of the shattering inequality](how-many-dissociated-subsets-a-passing-weighted-mask-contains.md#counting-one-binary-representative-per-sum)

To see the ordinary conditioning estimate, draw two independent fair binary words. A prescribed difference occurs with probability at most $2^{-R}$ after revealing the second word and the first word off a dissociated set. Conditional on exactly $m$ positive and $m$ negative differences, their supports are a uniform ordered pair of disjoint $m$-sets. This is exactly the Johnson difference law, since each such pair admits $\binom{2m}{m}$ common intersections to add. The conditioning probability

```math
  2^{-n}\binom{n}{2m}\,2^{-2m}\binom{2m}{m}\asymp n^{-1}
```

gives $D_n(y)\le O(n)2^{-R}$ for every $y$. This proves the reverse implication because $Y_n\ge Y_a/8$.

There is a direct finite bound without the conditioning loss. Write $r$ for the dissociated rank of $1,x^2,\ldots,x^{n-2}$. The even and odd members of a dissociated set are separately dissociated, and dividing the odd powers by $x$ gives even powers. Thus $r\ge\lceil R/2\rceil$. At every target,

```math
 \boxed{\displaystyle
 D_n(y)\le
 \frac{[z^{n/2}](1+z+z^2)^r(1+z)^{n-2r}}{\binom n{n/2}}
 \le(3/4)^r.}
```

To prove this, use the disjoint $m$-set description and label each position by $+$, $-$ or $0$. Select the $r$ adjacent pairs $(2i,2i+1)$ indexed by a dissociated set of even powers. Reveal the unordered labels of these pairs and all labels elsewhere. In every pair with precisely one zero, exchanging its labels adds $\pm(1-x)x^{2i}$ to the difference. Reveal the orientations of all other pairs. If there are $J$ remaining pairs, their fair independent orientations give $2^J$ distinct values, since $1-x\ne0$. This gives the upper bound $\mathbb E 2^{-J}$. The zero positions form a uniform $n/2$-subset. Weighting each singly occupied pair by $1/2$ gives the displayed coefficient.

After normalizing by the values at $z=1$, the numerator is the central probability for the sum of $r$ independent uniform digits from $`\{0,1,2\}`$ and $n-2r$ fair bits. Start with $n$ fair bits and replace two at a time by one uniform digit. At each replacement the remaining distribution is symmetric and unimodal about the integer $(n-2)/2$. Indeed convolution with a uniform interval preserves symmetric unimodality by taking sliding sums. The replacement changes the central probability by $(q_1-q_0)/6\le0$, where $q_0$ is the remaining central probability and $q_1$ its neighbor. Restoring the normalizations gives the factor $(3/4)^r$.

## An explicit power of the number of subset sums

Write $Y=Y_n$. At every sufficiently large eligible prime,

```math
         \ln Y\le n/60\qquad\Longrightarrow\qquad D_n(0)\ge Y^{-32}.
```

The proof works for every list in every abelian group along which $Y\to\infty$. On the prime schedule the singletons give $Y\ge n$, so the threshold is uniform. The earlier comparison gives an unspecified absolute power for general cube collisions using a fractional graph product. Here the component sums themselves provide the colorings. [Earlier power-law comparison](../../research/lehmer-mahler-measure/a-power-law-for-the-fixed-balanced-cube-collision.md) · [Zhu's fractional graph product theorem](https://doi.org/10.1016/j.ejc.2011.03.004)

For a prime $v$, form a graph on the $(2v-1)$-subsets of $4v-2$ sites. Two sets form an edge when each has $v$ sites outside the other. In an independent family distinct members never have intersection congruent to $2v-1$ modulo $v$, because the only possible such proper intersection is $v-1$. The Frankl–Wilson theorem bounds the family size by $\binom{4v-2}{v-1}$. Even the elementary polynomial bound $\sum_{j<v}\binom{4v-2}{j}$ suffices. For each member $A$ the polynomial $1-(\sum_{i\in A}X_i-(2v-1))^{v-1}$ over $\mathbb F_v$ is its indicator on the family. Multilinearization leaves at most this many monomials. By Stirling's formula the independence ratio is at most $\exp[-(\kappa+o(1))v]$, where $\kappa=4(\ln2-h(1/4))$ and $h(t)=-t\ln t-(1-t)\ln(1-t)$. [Frankl and Wilson, *Intersection theorems with geometric consequences*](https://doi.org/10.1007/BF02579457)

Put $u=\ln(2Y)$. Choose a constant $\lambda$ with $1/\kappa<\lambda<32/(24\ln2)$, for example $\lambda=1.92$. By the prime number theorem there is an odd prime $q=(\lambda+o(1))u$. Choose the nonnegative integer $b$ so that $w=m-bq$ is odd and $3q\le w<5q$. This is possible since admissible remainders of the required parity are spaced by $2q$ and $m>5q$ for large $Y$. By the three-primes theorem with almost equal summands, $w=q_1+q_2+q_3$ for primes $q_i=w/3+O(w^{2/3})$. Each of the four primes $q,q_1,q_2,q_3$ is thus at least $(\lambda-o(1))u$, and every one of their graphs has independence ratio below $1/(2Y)$ for sufficiently large $Y$. [Matomäki, Maynard and Shao, *Vinogradov's theorem with almost equal summands*](https://arxiv.org/abs/1610.02017)

Partition the $n$ sites into four components and padding. In the $q$ component replicate each of its $4q-2$ graph positions $b$ times. Use single copies in each $q_i$ component. This leaves $2(b+3)$ padding positions. An endpoint chooses all copies of its selected positions and a fixed $b+3$ of the padding positions. Every endpoint has size $2m$. Choosing an edge in every component gives a pair with directed difference $bq+\sum q_i=m$ and intersection $m$.

In each component color each vertex by the sum of its selected copies. Every such color is among the $Y$ original subset sums. Writing $V$ for the component vertex set, every coloring therefore has at least $|V|/2$ monochromatic edges. Indeed in each color class one can delete one endpoint per internal edge to leave an independent set, and $Y$ independent sets have total size at most $|V|/2$. The fraction of monochromatic edges is at least $1/|V|$. For any placement of the components, independently choosing a uniform ordered edge in each makes all four component sums agree with probability at least the product of these fractions. A uniform permutation of the original sites takes any fixed resulting edge pair uniformly onto the required shell. Consequently

```math
          D_n(0)\ge \exp[-4\ln2\,(q+w)]
                    \ge \exp[-(24\lambda\ln2+o(1))u]\ge Y^{-32}.
```

The strict upper bound on $\lambda$ absorbs the error and the $\ln2$ in $u$.

## The exponent measured by this shell on long prefixes

At a sufficiently large eligible prime with a collision, fix the nontorsion unit whose ternary zero relations agree on the entire original prefix. Let $d$ be its degree and $H$ its logarithmic measure. Write $n=4\lfloor a/4\rfloor$ as above and $u=-n^{-1}\ln D_n(0)$. There are absolute constants $c,C>0$ such that, when $H$ is small and $d\ln(2n)/(nH)$ is sufficiently small,

```math
 H-C\left(H e^{-c/H}+\frac{\ln(2n)}n\right)
 \ \le\ u\ \le\ H+C\left(H e^{-c/H}
               +\sqrt{\frac{H d\ln(2n)}n}\right).
```

In particular $u/H\to1$ if $H\to0$ and $d\ln(2n)=o(nH)$. The error bound is independent of the number of expanding or contracting conjugates. An arbitrary admissible input need not satisfy the displayed width condition. [Exact transfer of the zero relations](a-local-weighted-subset-test-on-arbitrarily-short-prime-power-prefixes.md#a-choice-of-prefix-that-works-at-every-prime)

Here is how to obtain the estimate. For native iid signed digits with each sign having probability $v\in[1/6,1/3]$, $g=1$ is allowed in the torus integral of the random-permutation bound, uniformly in $v$. Indeed the two pairs involving the zero symbol alone contribute $16v(1-2v)\ge16/9$. Before conditioning on the digit counts, there is no multinomial factor. Take $r$ nearest to $1/(2H)$. The Poisson formula in that bound shows that for **all** lengths $l$ the zero probability is at most $\exp[-lH+Cl\eta]$, where $\eta=H e^{-c_0/H}$ with an absolute $c_0>0$. At $v=1/4$, conditioning on the central type costs only $O(n)$ and gives the stated lower bound for $u$. [Torus bound, uniform in the signature](random-permutations-that-recover-every-subset-of-a-prime-power-list.md#a-bound-using-all-conjugates)

For the other inequality apply the two-block and correction-block estimate to the native list. Its input is exactly this iid bound for $1/6\le v\le1/3$, together with the elementary lower bound $\exp[-lH-O(d\ln(2n))]$ for the unconditioned fair difference collision at $d\le l\le n$. The latter is Cauchy–Schwarz and the archimedean count of subset sums. Its conclusion, equation (5) of the cited proof, is $u\le H+O(\sqrt{H(\eta+d\ln(2n)/n)})$. Substitution and decreasing $c$ finish the argument. Equality of ternary zero relations transfers the probability itself back to the original prime. [Balanced composition and the correction block](../../research/lehmer-mahler-measure/the-leading-collision-exponent-at-exactly-balanced-composition.md#choosing-two-long-blocks-and-a-correction-block)

## An exact count on eight original positions

Put $x=2^{86}+17$ and $p=x^3-x-1$. Here $p$ is prime, $\lceil\log_2p\rceil=259$, and the first 258 positive powers of $x$ are different from one modulo $p$. Thus $a=n=8$ and $m=2$. Of the $\binom82\binom62=420$ ordered disjoint pairs, exactly twelve have equal sums. The shell probability at zero is $1/35$. For example $1+x^4=x^2+x^3$ follows by multiplying the defining polynomial by $x-1$.

These quantities, including primality, can be reproduced in PARI/GP.

```gp
x = 2^86 + 17;
p = x^3 - x - 1;
print(isprime(p), " ", logint(p, 2) + 1);
print(prod(i=1, 258, Mod(x,p)^i != 1));
v = vector(8, i, Mod(x,p)^(i-1));
pairs = concat(vector(7, i, vector(8-i, k, [i,i+k])));
count = 0;
for(i=1,#pairs, for(j=1,#pairs, A=pairs[i]; B=pairs[j]; if(#setintersect(A,B)==0 && v[A[1]]+v[A[2]]==v[B[1]]+v[B[2]], count++)));
print(count, "/", binomial(8,2)*binomial(6,2));
```

# All binary entropies at a radical generator of the same subgroup

Let $n=\lceil\log_2p\rceil$, $w=\lfloor n/(\log n)^4\rfloor$, and let $x\in\mathbb F_p^\times$ have order at least $n$. Write $Y_N(x)$ for the number of ordinary binary sums of the first $N$ powers and $g(x)=n^{-1}\log Y_n(x)$. Let $u(x)$ be minus $1/n$ times the log of the largest endpoint probability under independent fair bits at the full width. All sufficiently large primes in one set of relative density one satisfy the following assertions simultaneously for every $x$ with $u(x)$ below an absolute positive constant. Small $g(x)$ suffices since $u(x)\le g(x)$.

There are an integer $m$ coprime to $p-1$ and the unique $y$ with $y^m=x$ such that $y$ generates the same subgroup, and no nonzero integer polynomial of degree at most $w$ and coefficient height at most $n^3$ vanishes at $y$ modulo $p$. For every $1\le N\le n$, two binary words of width $N$ have the same value at $y$ **if and only if** their restrictions to each residue class modulo $m$, read in order with radix $x$, have the same value separately. This gives the exact identity

~~~math
            Y_N(y)=\prod_{0\le j<\min(m,N)}Y_{N_j}(x),
            \qquad N_j=1+\left\lfloor\frac{N-1-j}{m}\right\rfloor .
~~~

Let $E_{q,N}(z)$ be the Rényi entropy of the endpoint for independent fair binary digits at $z$, in natural logarithms. This includes log support at $q=0$, Shannon entropy at $q=1$ and negative log maximum atom at $q=\infty$. For all orders simultaneously,

~~~math
  1\le \frac{E_{q,n}(y)}{E_{q,n}(x)}
     \le 1+O\big((\log\log n)^{-2}\big),\qquad 0\le q\le\infty .
~~~

In particular $0\le g(y)-g(x)\ll\log\log n/(\log n)^3$, also when the starting rate is a fixed small constant. At each subgroup and Rényi order for which the minimum normalized entropy is sufficiently small, imposing the polynomial test on its generators changes that minimum by a factor between $1$ and $1+O((\log\log n)^{-2})$. Apply the displayed inequality to a minimizing generator, using $u(x)\le E_{q,n}(x)/n$. The proof gives an additive comparison at every shorter width for every distribution of the bits, including prescribed erasures, after a stated coordinate permutation. If $x$ already passes the polynomial test one may take $m=1$. These results strengthen the earlier same-order replacement, whose bound for log support included an additive term $Ce^{-c/g(x)}$. [Earlier same-order replacement](a-generator-of-the-same-order-with-no-short-relation-and-nearly-the-same-binary-growth.md)

## Choosing a prime radical of full degree

Suppose $x$ fails the polynomial test. The observed-atom inverse supplies a marked nontorsion unit $\alpha$, whose minimal polynomial $P$ satisfies $P(x)=0$, has degree $d<n$, and has log Mahler measure $H\ll u(x)$. Shrink the absolute small-rate threshold so that $H<\tfrac12\log2$. On each prime dyad there are $\exp(O(n/\log n))$ possible $P$ of this degree and measure. There are also $\exp(O(w\log n))$ nonzero tested polynomials $F$. If $P$ does not divide $F$, then $\log|\operatorname{Res}(P,F)|\le d\log((w+1)n^3)+wH$. Discarding prime divisors of these nonzero integers across the catalogues costs $X^{o(1)}$ primes on the dyad $(X,2X)$. Thus $P$ divides the observed relation on the remaining primes and $d\le w$. Write $K=\mathbb Q(\alpha)$. [Observed-atom inverse and measure bound](../../research/lehmer-mahler-measure/what-one-slow-binary-endpoint-costs-on-every-subset-of-its-sites.md) · [Degree bound from the observed atom](../../research/lehmer-mahler-measure/binary-growth-from-the-order-or-a-moving-rational-return.md#lifting-with-the-observed-atom) · [Bounded-measure census](../2026-12-11/counting-bounded-mahler-polynomials-by-sampling-the-exterior-factors.md)

The product of all primes $l$ for which $\alpha$ is an $l$-th power in $K$ is $O((\log(2d))^3)$. To see this, take any finite product $b$ of distinct such primes. In an abelian group a common $a$-th and $c$-th power is an $ac$-th power when $a,c$ are coprime, by Bézout. Thus $\alpha=\gamma^b$ for some $\gamma\in K$. The root $\gamma$ is an algebraic unit and generates $K$ since $\mathbb Q(\alpha)\subseteq\mathbb Q(\gamma)\subseteq K$. Its log Mahler measure is $H/b$. Voutier's lower bound, with bounded degrees covered by finiteness, gives $H/b\gg 1/(\log(2d))^3$. The bound on every finite product proves the assertion. [Voutier's degree-dependent height bound](https://doi.org/10.4064/aa-74-1-81-95)

Put $z=5\log\log n$. On a density-one set of primes one has

~~~math
                   \sum_{l\le z,\ l\mid p-1}\log l\le z/10
~~~

where $l$ runs over primes. Indeed on a binary dyad $(X,2X)$ the width is fixed. Brun–Titchmarsh bounds the mean of the sum by $O(\sum_{l\le z}\log l/(l-1))=O(\log z)$, using partial summation and the prime number theorem. Markov's inequality and summation of the dyadic exceptional sets give the claim. Meanwhile $\sum_{l\le z}\log l\sim z$, and the primes excluded by the preceding power condition cost at most $3\log\log(2d)+O(1)\le(3/5+o(1))z$. Hence there is a prime $l\le z$ avoiding both restrictions, uniformly for every marked source. It is odd since $p$ is odd. [Brun–Titchmarsh theorem](https://encyclopediaofmath.org/wiki/Brun-Titchmarsh_theorem)

Choose the least power $m=l^j$ with $dm>w$. Then $w<dm\le zw$. Since $\alpha$ is not an $l$-th power in $K$, Capelli's binomial criterion says that $T^m-\alpha$ is irreducible over $K$. If $\beta^m=\alpha$, then $[\mathbb Q(\beta):\mathbb Q]=dm$, and its minimal polynomial is $Q(T)=P(T^m)$ with log Mahler measure $H$. The $m$-th power map is an automorphism of $\mathbb F_p^\times$, so $y$ exists, has the same order as $x$, and $Q(y)=0$. [Capelli's criterion, Theorem 8.1](https://arxiv.org/pdf/0904.3057#page=27)

For any tested polynomial $F$, $Q$ has larger degree. Its nonzero integral resultant with $F$ has log absolute value at most $dm\log((w+1)n^3)+wH=o(n)$ and so is not divisible by $p$. For a binary difference $W$ of width at most $n$ which does not vanish at $\beta$, the log norm there is at most $dm\log n+(n-1)H<\log p$. Consequently the binary equality partition at $y$ is exactly the one at $\beta$. The same bound with $d$ in place of $dm$ lifts every binary equality at $x$ to $\alpha$. Finally, $1,\beta,\ldots,\beta^{m-1}$ are independent over $K$. Splitting $W$ by its exponent modulo $m$ proves the asserted partition and count identities. [Earlier full-degree radical endpoint bounds for a fixed source](../2026-12-12/how-many-distinct-native-endpoints-can-merge-at-a-full-degree-radical.md)

## What merging consecutive blocks can cost

For width $N$, first split the word at $x$ into consecutive blocks of lengths $N_0,N_1,\ldots$ as above. Move the digits of each block, in their original order, to the corresponding residue class modulo $m$ in the word read at $y$. The new endpoint records exactly the tuple of native block sums at $\alpha$. The original endpoint is a function of this tuple, by concatenation. This permutation is defined separately for each $N$. It leaves an independent identically distributed bit law unchanged.

Suppose two adjacent blocks of lengths $a,b$ are merged. For a fixed value of the concatenation, choose one decomposition into lower and upper endpoints. Any other upper endpoint differs from the reference by an algebraic integer $\delta\in\mathbb Z[\alpha]$. Where $|\sigma\alpha|\le1$, its magnitude is at most $b$ by the upper-block difference. Where $|\sigma\alpha|>1$, it is at most $a$ because $\alpha^a\delta$ is a lower-block difference. Distinct possible values of $\delta$ have distance at least one in the maximum of the real and complex embedding moduli, by the norm of a nonzero algebraic integer. Subdividing the embedding box into cubes of real side $1/3$ therefore bounds the number of possible $\delta$ by $(C\max(a,b))^d$. The choice of upper endpoint determines the lower one. [Two-block carry sets](../2026-12-12/how-two-block-carries-bound-the-upper-edge-of-the-ordinary-graph.md)

Put $h=\min(m,N)$ and $b_0=\lceil N/m\rceil$. Merge neighboring blocks up a binary tree, padding with empty blocks up to the next power of two. At level $j\ge1$ each merge has children of length at most $2^{j-1}b_0$ and there are at most $2h/2^j$ nodes. For $h\ge2$, summing the logs of the bounds at the nodes gives $O(d(h-1)\log(2+b_0))$, since $\sum_{j\ge1} j/2^j<\infty$. For $h=1$ the tuple and the concatenation coincide. Thus each concatenated value has at most $\exp(Cd(h-1)\log(2+b_0))$ possible tuples.

Under a deterministic map with at most $B$ preimages per point, every Rényi entropy of order $0\le q\le\infty$ decreases by between zero and $\log B$. For $q\notin\{0,1,\infty\}$ this follows by the power-mean inequality on each fiber. The remaining orders follow by the support bound, conditional entropy or maximum atom. For any law on the original word and its permutation at $y$, the difference between the new and old endpoint entropies is therefore in

~~~math
                       [0,\ C d(h-1)\log(2+\lceil N/m\rceil)] .
~~~

At full width the upper bound is $O(w\log n\log\log n)$. Every fair-word Rényi entropy is at least the negative log maximum atom, which at order at least $n$ is $\gg n(\log\log n/\log n)^3$ at every sufficiently large prime. Dividing proves the relative estimate uniformly in the entropy order. The construction gives no absolute lower bound for the normalized full-width entropy. [All-prime maximum-atom lower bound, equation (1)](../../research/lehmer-mahler-measure/lifting-small-geometric-binary-fibers-at-every-prime.md)

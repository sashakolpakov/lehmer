# Exact interleaving at many roots of one slow multiplier

For an odd prime $p$ let $n=\lceil\log_2p\rceil$, $v=\lfloor\sqrt n\rfloor$, and $Q=2^v$. Let $S_L(x)$ be the residues represented by ordinary binary sums on $1,x,\ldots,x^{L-1}$, and $qS_L(x)$ their $q$-fold sumset. Write $E=10^{100}$. Call a count $Y$ in the interval if

~~~math
                         2^{(E-1)n}\lt Y^{100E}<2^{(E+1)n}.
~~~

Fix $m\ge2$. At a multiplier $y$ require uniqueness of the index multiset for sums of $j$ powers among its first $\lfloor(j/32)(128p)^{1/(2j)}\rfloor$ powers, for every $2\le j\le m$. Repetitions are allowed within each multiset. Below, each root index $b$ is coprime to $p-1$, so $y^b=x$ has one solution in the field, of the same multiplicative order as $x$.

If the uniform exponential bound for ordinary cyclic subset sums fails, the following occurs at a positive proportion of primes in every sufficiently large dyad $(2^{n-1},2^n]$. There is one residue $x$ of order greater than $\sqrt{8p}$ passing the multiset tests, with both $|S_n(x)|$ and $|QS_{n+v}(x)|$ in the interval. For this **same** $x$ the following two conclusions hold, with positive constants independent of $n$.

* At least $c n$ distinct indices $b\le n$ give roots $y$ passing the multiset tests with $|S_n(y)|$ in the interval. At each of them splitting the ordinary word by its exponent modulo $b$ gives an exact product of support sizes.
* At least $c'\sqrt n$ distinct indices $b\le\sqrt n$ give roots $y$ passing the same tests with **both** $|S_n(y)|$ and $|QS_{n+v}(y)|$ in the interval. The splitting is exact at every digit cap $1\le q\le Q$ and every width $b\le L\le n+v$.

More explicitly, with $L=bh+r$ and $0\le r<b$, the exact product is

~~~math
          |qS_L(y)|=|qS_h(x)|^{b-r}|qS_{h+1}(x)|^r.                  \tag{1}
~~~

The equality says that two separate choices of endpoints in the $b$ residue classes give distinct residues. Every count and equality in these assertions is testable in the finite group. Distinct indices give distinct multipliers, since a common solution for $b\ne b'$ would have order dividing $|b-b'|\le n$. The constants and the proportion of primes can depend on $m$ and on the chosen algebraic source.

Thus either of two uniform upper bounds on a density-one set of primes would suffice for the full problem. At some fixed $m$, it suffices to bound the largest number of passing roots over a single such $x$ by $o(n)$ in the first test, or by $o(\sqrt n)$ in the second. An earlier result produced many small ordinary supports at one exact order by taking roots. Here the supports have a prescribed narrow size, the interleaved sums are injective, and the long multiset tests hold at the same roots. [Numerical interval, multiset tests and transfer to primes](how-far-distinct-multiset-sums-can-persist-in-a-slow-prime-cycle.md#a-single-numerical-band-in-the-original-finite-group-suffices) · [Earlier common-order count](../2026-12-09/testing-lehmer-only-at-orders-above-any-fixed-power-of-the-prime.md#many-multipliers-of-the-same-high-order)

## The exact product before reduction

Put $`h_*=(\log2)/100`$ and $`\eta=h_*/E`$. Under failure choose a fixed nontorsion unit $\alpha$ without any nonzero relation of at most $2m$ terms with coefficient magnitudes at most $m$, with $`H=\log M(\alpha)\in[h_*,h_*+10^{-107})`$. For $K_j=|S_j(\alpha)|$ the binary support estimate gives $\log K_j\ge (H-10^{-105})j$ at every width. The embedding box gives $\log K_j\le jH+d\log(6j)$, with $d=[K:\mathbb Q]$ for $K=\mathbb Q(\alpha)$. Thus for all $j\ge j_0(\alpha)$,

~~~math
            h_*-\eta/2\le j^{-1}\log K_j\le h_*+\eta/2 .             \tag{2}
~~~

The same upper estimate at cap $q$ is $jH+d\log(6qj)$. [Construction of the source and all-width lower bound](how-far-distinct-multiset-sums-can-persist-in-a-slow-prime-cycle.md#a-single-numerical-band-in-the-original-finite-group-suffices)

In the free part of the unit group of $K$, let $g\ge1$ be the gcd of the coordinates of $\alpha$ in a basis. If $(b,g)=1$ and $u^b=\alpha$, put $e=[K(u):K]$. Taking relative norms gives $N(u)^b=\alpha^e$, whence $b\mid eg$. Thus $e=b$, the minimal polynomial of $u$ is $P(T^b)$ where $P$ is that of $\alpha$, and $\log M(u)=H$. The $b$ elements $1,u,\ldots,u^{b-1}$ are independent over $K$. Grouping the digit words by exponent modulo $b$ proves (1) over the number fields, with $u,\alpha$ in place of $y,x$. In particular $u$ also has no relation of the prescribed sparsity and coefficient size. At least one of its grouped coefficient polynomials would be a nonzero relation at $\alpha$.

Choose $a>0$ small enough that $\lfloor1/(2a)\rfloor\ge j_0$ and $2a<1$. For $an\le b\le2an$, (2) applied in every lane gives the narrow binary interval at $u$. For $a'\sqrt n\le b\le2a'\sqrt n$ the ordinary estimate applies as well. Taking $a'>0$ sufficiently small, with $2a'<1$ and $2a'd\log2<\eta/4$, gives at the larger digit cap

~~~math
       \log|QS_{n+v}(u)|
       \le (n+v)H+bd\log(6Q(n+v)) < (h_*+\eta)n
~~~

for all large $n$. The lower bound comes from the ordinary count. The same reasoning gives both estimates at the anchor $\alpha$.

## Preserving all the endpoint distinctions

For the square-root range the norm of any nonzero difference of two capped words of width at most $n+v$ at $u$ is bounded in absolute value by $(Q(n+v))^{bd}e^{(n+v)H}<p$ for large $n$, by the choice of $a'$. Consequently every native distinction survives at every scalar reduction. Formula (1) holds there at all indicated caps and widths, since an individual lane equality is also a full word equality. At the anchor the same argument with $b=1$ applies.

For the linear range a direct prime sieve gives the stronger statement that all native distinctions survive for **every** tested $b$ outside $O_\alpha(X^{0.021})$ primes of a dyad, where $X=2^{n-1}$. For each $b$ with $(b,g)=1$ select one word for each native endpoint. There are fewer than $2^{(1+1/E)n/100}$ representatives, uniformly in this range. Each pair has nonzero difference at $u$ of log absolute norm at most $bd\log(2n)+nH=O_\alpha(n\log n)$. If any pair agrees at any scalar reduction, its prime divides that norm. Sum over all pairs and all $b\le n$ in the range. The squared count contributes $X^{(1+1/E)/50}$ up to a constant, and the polynomial factors in $n$ fit inside the claimed exponent. This proves full binary injectivity on the native endpoints even though the degree $bd$ may be proportional to $\log p$.

## Keeping the long multiset tests at many roots of the same anchor

Use weight $\log p$ per scalar prime-root pair. The total weight at $P$ on the dyad is $(1+o_\alpha(1))X$ by the prime ideal theorem. Orders at most $\sqrt{8p}$ cost at most $(8H+o_\alpha(1))X$ by summing the log norms of $\alpha^j-1$ for $j\le4\sqrt X$.

For each admissible $b\le n$, the weight of scalar roots of $P(T^b)$ failing any of the prescribed multiset tests is less than $X/1000$ eventually, uniformly in $b$. This includes the anchor at $b=1$. To check it, normalize a multiset collision by subtracting its smallest index so one side contains zero. At width $w=\lceil(j/32)(256X)^{1/(2j)}\rceil$ there are at most $2\binom{w+j-1}{j-1}\binom{w+j}{j}$ choices of words. Only formal differences which are nonzero are tested. None vanishes at $u$, and each log norm costs at most $bd\log(2j)+wH$. Distinct scalar roots at a prime contribute their log weights to the norm with multiplicity, by the resultant or by the nullity of multiplication modulo $p$. The terms with $bd=O_\alpha(\log X)$ are $o_{\alpha,m}(X)$. The leading cost divided by $X$ is at most

~~~math
 512 H\sum_{j=2}^{m}\frac{(j/32)^{2j}}{(j-1)!j!}
 \le512H\sum_{j=2}^\infty j(3/32)^{2j} < 1/1000 ,
~~~

using $H<0.0071$. [Normalized multiset count](how-far-distinct-multiset-sums-can-persist-in-a-slow-prime-cycle.md#counting-unordered-tuples-keeps-the-total-loss-bounded-at-all-arities)

To retain a positive fraction of *all integer indices* in each interval, fix a large integer $A$ after $\alpha$ is chosen. Sample the indices $b\equiv1\pmod{g A!}$ in each of the two intervals. Call the two lists $I_1,I_2$. Their sizes are positive constant multiples of $n,\sqrt n$, respectively, asymptotically. For $p$ in the dyad the fraction of either list with $(b,p-1)>1$ is at most

~~~math
        \sum_{\substack{q\mid p-1\\q>A\ {\rm prime}}}\frac1q+
        \frac{\omega(p-1)}{|I_i|}.
~~~

Indeed a prime dividing the common modulus divides none of the sampled indices, and every remaining prime removes at most $|I_i|/q+1$ of them. The mean of the first term over the dyad is $O(1/A)+o(1)$ by Brun–Titchmarsh up to $\sqrt X$ and the pointwise bound $O(1/\sqrt X)$ beyond it. The mean of $\omega(p-1)$ is $O(\log\log X)$ by the same bound and the reciprocal-prime sum. Each prime has at most $d$ roots at the anchor, so $A$ can be chosen so that the total lost log weight, averaged over each list, is below $X/100$. [Brun–Titchmarsh inequality as used for these index counts](../2026-12-09/testing-lehmer-only-at-orders-above-any-fixed-power-of-the-prime.md#many-multipliers-of-the-same-high-order)

When $(b,p-1)=1$, distinct anchor roots have distinct $`b`$th roots. Hence the multiset losses just estimated for $P(T^b)$ bound the losses of anchor-root pairs at each $b$. For either list, anchor-root pairs missing at least half its indices through noncoprimality or multiset collisions have total weight at most $2(1/100+1/1000)X$. Delete these pairs for both lists, the low-order anchors, the failing multiset tests at the anchor, and the negligible primes from the ordinary-word sieve. More than half the initial weight remains for large $X$. Each retained pair has at least half of each list furnishing the claimed roots. The bound of $d$ roots per prime gives positive relative prime density in each dyad. The argument gives a conditional lower count for simultaneous slowly growing roots. A uniform upper count forcing exponential growth remains open.

## One finite word determines all endpoint multiplicities

For a width $L$ and a residue $z$, let $a_L(w;z)$ be the number of binary words with endpoint $w$. Form the finite Dirichlet polynomial $D_L(s;z)=\sum_{w\in S_L(z)}a_L(w;z)^{-s}$. At $s=0$ this counts all endpoints, including those of equal multiplicity. Whenever (1) holds for the binary prefix, every endpoint is produced by a unique tuple of lane endpoints. The number of words producing it is the product of their multiplicities. Hence

~~~math
             D_n(s;y)=D_h(s;x)^{b-r}D_{h+1}(s;x)^r
~~~

identically for complex $s$. Injectivity persists on removing sites. In particular $D_{bh}(s;y)=D_h(s;x)^b$ is an actual integer convolution power on the multiplicative monoid of positive integers.

In the linear-range proof one may use $n/(h+1)<b\le n/h$ for any fixed $h\ge j_0(\alpha)$. Its positive length as a fraction of $n$ suffices for the averaging argument. Thus on a positive fraction of each large dyad a common $h$-site histogram gives the entire multiplicity distribution at $\gg_{\alpha,h} n$ different roots, through width $bh$ at each. Both $h$ and the native histogram may be fixed before the prime varies. The proof supplies no degree-independent upper bound for $h$. Indeed for $h\le d$ the first $h$ native powers are rationally independent, so all $2^h$ binary words have distinct sums.

For a finite example take $p=100019$, $x=3083$ and its unique cube root $y=88814$. Then $x^2=x+1$ in the field. Direct enumeration gives seven ordinary endpoints at width three and twelve at width four at $x$. At $y$ the counts at widths eleven and twelve are $7\cdot12^2=1008$ and $12^3=1728$, respectively. The distinction between caps can be seen in the same field. At cap two and width ten, enumeration at $y$ gives $13297$, below the lane product $19^2\cdot37=13357$. This example illustrates the exact test, independently of the narrow interval.

## An equivalent test using only ordinary binary words

Fix any $m\ge2$. For $s>0$ count the $b\le n$ coprime to $p-1$ for which $y^b=x$, both $x,y$ pass the multiset tests, both ordinary width-$`n`$ supports have size less than $e^{sn}$, and (1) holds at $q=1,L=n$. Take the maximum over $x$ of order greater than $\sqrt{8p}$, assigning zero if the list is empty.

The uniform gap is equivalent to the existence of $s>0$ for which this maximum is $o(n)$ on a density-one set of primes. A gap implies that for some $s$ there are no such small supports outside a density-zero set, by the finite-field formulation at the ordinary width. For the reverse direction fix any $s>0$ under failure. Choose the sparse-relation-free source with $`0<H<\min(s/4,h_*/2)`$ by powering a sufficiently small source. The same embedding estimate gives $`\log K_j/j<\min(s,h_*)`$ beyond a fixed $j_0$. The linear-range proof, with this upper bound in place of (2), now gives a positive multiple of $n$ qualifying roots at one residue on a positive fraction of every large dyad. The lower side of the numerical interval is unnecessary for this version. [Finite-field formulation, Theorem 4(c)](https://arxiv.org/pdf/1810.13363#page=3)

## A growing divisor lattice specified before the prime

There is also a simultaneous version in which the indices are independent of the source. For large $n$ put $w=\log n$ and let $b_n$ be the product of the primes in $[w/8,3w/8]$. The prime number theorem gives

~~~math
 b_n=n^{1/4+o(1)},\qquad
 k_n=\#\{t:t\mid b_n\}
   =\exp\left((\log2/4+o(1))\frac{\log n}{\log\log n}\right).
~~~

All prime divisors of $b_n$ eventually exceed the fixed $g$, and their reciprocal sum is $O(1/\log\log n)$. By Brun–Titchmarsh the fraction of primes in the dyad with $(b_n,p-1)>1$ tends to zero. For every remaining prime, each divisor $t\mid b_n$ gives one root $y_t^t=x$. They obey $y_t=y_{b_n}^{b_n/t}$ and are distinct for high-order $x$. Since $b_n=o(\sqrt n)$, the square-root-range norm argument, uniformly for $t\mid b_n$, gives both narrow sizes and the exact factorization (1) for all the indicated caps and widths. In particular these equalities hold throughout a collection of divisors closed under gcd and lcm whose size tends to infinity.

At a positive fraction of primes one can in addition require the multiset tests at **every** $y_t$ if the window at arity $j$ is replaced by $\lfloor(j/32)(128p/k_n)^{1/(2j)}\rfloor$. In the norm estimate above the leading loss for each divisor is divided by $k_n$. Ceiling errors and the $td\log(2j)$ terms still give $o(X)$ in total, since $m$ is fixed, $t\le b_n=O(n^{1/3})$, $k_n=n^{o(1)}$, and the omitted terms have powers of $X$ at most $1-1/(2m)$. Summing over the whole lattice leaves the same total leading loss below $X/1000$. One can keep the original window at any one designated divisor as well, at additional cost at most $X/1000$. The remaining high-order weight is again a positive fraction of $X$. Thus the step counts in this version are prescribed functions of the bit width, while the exponent of $p$ in each uniqueness window remains $1/(2j)+o(1)$.

# A single sum of two dilates at the bit length of the count

## One fixed shift rule

Let $p$ be prime, $`N=\lceil\log_2p\rceil`$, $`x\in\mathbb F_p^\times`$ and

~~~math
        W_i=\sum_{j=0}^{i-1}\{0,x^j\},\qquad
        n=\lfloor\sqrt N\rfloor,\qquad
        W=W_n,\qquad M=|W|,\qquad m=\lceil\log_2 M\rceil .
~~~

In particular $1\le m\le n$. Consider a single sum of two dilates at **shift $m$**, even if this is much shorter than the word. In the following assertions the constants are positive and absolute.

**Theorem.** The following statements are equivalent.

1. For every sufficiently large $p$ and every $x$ of order at least $N$, one has $`|W_N|\ge2^{cN}`$.
2. For every sufficiently large $p$ and every $x$ of order at least $N$,
   ~~~math
                  \boxed{|W+x^m W|\ge M^{1+\epsilon}.}               \tag{1}
   ~~~
3. On a set of primes of natural density one, at every sufficiently large prime of the set, (1) holds for every $x$ with $`\sqrt p<\mathrm{ord}_p(x)\le(p-1)/2`$.

One may use **any prescribed** integer $n=n(p)\to\infty$ with $n=o(N)$ throughout instead. In particular the smaller test can use $`n=\lfloor\log_2 N\rfloor`$. There is no minimization over auxiliary sets, no choice of shift constant and no assumption about the first collision.

If statement 1 holds, every $`\epsilon<c/4`$ works in statement 2. If statement 1 fails, then for every sufficiently small positive logarithmic Mahler measure $h$ of a nontorsion unit, the exponent

~~~math
            \frac{\ln |W+x^mW|}{\ln M}-1
~~~

approaches $h/\ln2$ on reductions of that unit in the order interval of statement 3. Such reductions occur at a positive proportion of primes in every sufficiently large dyadic interval for that unit.

The theorem gives an alternative to the [geometric progression test](long-geometric-progressions-inside-a-set-with-small-additive-growth.md#a-sufficient-statement-using-two-set-operations). It asks for growth of one particular sum of dilates. The existence of a uniform $\epsilon$ in (1) remains open.

## Appending one shifted copy at a time

Set $y=x^m$ and $`K=|W+yW|/M`$. We prove at each input that

~~~math
           |W_N|\le M K^{4\lceil(N-n)/m\rceil}
                                \qquad (n\le N).                      \tag{2}
~~~

We give the details so that no dimension-dependent covering constant enters. We use the following elementary form of the Petridis argument. For finite nonempty $A,B$ choose $\varnothing\ne Z\subseteq A$ minimizing $`k=|Z+B|/|Z|`$. Then

~~~math
                   |Z+B+F|\le k|Z+F|
~~~

for every finite $F$. Indeed order its elements and add one translate at a time. If $Z'$ consists of those $z\in Z$ for which $z+f$ was already present in $Z+F$ before the new translate, then $Z'+B+f$ was already present on the left. The gain there is at most $`|Z+B|-|Z'+B|\le k(|Z|-|Z'|)`$, as required.

Take any two successive sets $U=y^iW$, $V=y^{i+1}W$. They have size $M$, each is centrally symmetric up to translation, and $`|U+V|=KM`$. The preceding lemma with $A=V,B=U$ gives $`|2U|\le K^2 M`$, by iterating from its minimizing subset twice. It also gives $`|2U+Z|\le K^2|Z|`$ for the same subset $Z\subseteq V$. For any nonempty finite sets $P,Q,R$ one has

~~~math
               |P+Q|\,|R|\le |P+R|\,|Q-R|.
~~~

Indeed fix one representation of each sum and add and subtract the same element of $R$ in the two coordinates. Thus

~~~math
       |2U+V|\le |2U+Z|\,|V-Z|/|Z|\le K^4 M,
~~~

since $`|V-Z|\le |V-V|=|2V|=|2U|`$. Here $2U=U+U$. A further use of the same inequality with $P=X,Q=U+V,R=U$ yields

~~~math
       |X+U+V|\le |X+U|\,|U+V-U|/M\le K^4 |X+U|.
~~~

We used $-U$ equal to a translate of $U$. Taking $X$ to be the sum of earlier copies, starting with $`\{0\}`$, proves

~~~math
                  |W+yW+\cdots+y^kW|\le M K^{4k}.
~~~

Each of the first $n+km$ positions lies in at least one block since $m\le n$. Assign each bit to one such block and set all its other copies to zero. This proves (2).

Under statement 1, $\ln M\le n\ln2=o(N)$, and $m\ge\ln M/\ln2$. With $k=\lceil(N-n)/m\rceil\le N/m$, (2) therefore implies

~~~math
          \frac{\ln K}{\ln M}
          \ge \frac{c N\ln2-\ln M}{4k\ln M}
          \ge \frac14\left(c-\frac nN\right) .
~~~

This proves statement 2 and hence statement 3.

## Matching the exponent at a fixed unit

Let $\alpha$ be a nontorsion algebraic unit of degree $d$ and log measure $`0<h\le\frac12\ln(49/48)`$. In this paragraph form the same sets in $\mathbb Z[\alpha]$. By [binary rounding (8)](../2026-12-19/a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md#ordinary-subset-sums) and the norm packing bound,

~~~math
     ih\le \ln|W_i|\le \ln|W_i+W_i|\le ih+O_\alpha(\ln(2i)).
~~~

For the upper bound one may enclose all the digit sums at each embedding $\sigma$ in a disk or interval of radius $`2i\max(1,|\sigma\alpha|)^i`$ and count translates of a fixed bounded fundamental cell of the embedded order. A complex conjugate pair contributes two real dimensions. For any $1\le m\le n$,

~~~math
         W_{n+m}\subseteq W_n+\alpha^m W_n\subseteq 2W_{n+m} .
~~~

Consequently, at the specified $m$,

~~~math
   \ln M=nh+O_\alpha(\ln(2n)),\quad
   m=nh/\ln2+O_\alpha(\ln(2n)),\quad
   \frac{\ln|W+\alpha^m W|}{\ln M}-1
                 =\frac h{\ln2}+O_\alpha\left(\frac{\ln(2n)}n\right). \tag{3}
~~~

The [fixed-field order argument](long-geometric-progressions-inside-a-set-with-small-additive-growth.md#choosing-the-order-and-the-final-prime) with $`q=2,H_0=1`$ gives reductions in the order interval of statement 3 at a positive proportion of primes in every sufficiently large dyadic interval. At each such prime all equalities in (3) transfer exactly as equalities of finite counts. Indeed any comparison of two digit sums in the sets above uses a polynomial of degree below $2n$ with coefficients of magnitude at most two. A nonzero value has absolute norm at most $`(4n)^d e^{2nh}<p`$ eventually since $n=o(N)$ and the field is fixed. Thus reduction preserves the whole partition, including $M$ and hence the prescribed $m$.

If statement 1 fails, the [equivalence with the unit gap](a-summable-comparison-on-a-single-prime-cycle.md#identifying-the-minima) supplies such $\alpha$ with $h$ arbitrarily small. For any proposed $\epsilon>0$ take $`h<\epsilon\ln2`$. Formula (3) violates statement 3 on a positive proportion of primes, proving the remaining implication.

## An equivalent test with two endpoints

One may replace (1) in either statement by the following implication for some absolute $\delta>0$,

~~~math
        |W+W|\le M^{1+\delta}
           \quad\Longrightarrow\quad
        |(W-W)\cap x^m(W-W)|\le M^{1-\delta}.                        \tag{4}
~~~

Indeed, put $D=W-W$ and take the map $(a,b)\mapsto a+y b$ on $W^2$. Inside a largest fiber the differences from a fixed first coordinate belong to $D\cap yD$, and determine the pair. Conversely add $(z,-z/y)$ for $z\in D\cap yD$ to one representative of each shifted sum. This is injective into $(W+D)^2$. It gives

~~~math
  \frac{M^2}{|W+yW|}\le |D\cap yD|
       \le\frac{|W+D|^2}{|W+yW|}.
~~~

If $`|W+W|\le M^{1+\delta}`$, the translate lemma above with $A=B=W$ gives $`|W+D|=|3W|\le M^{1+3\delta}`$. Thus (1) implies (4) with $\delta=\epsilon/7$. Conversely (4) implies (1) pointwise with $\epsilon=\delta/2$. If $`|W+W|>M^{1+\delta}`$ then $`|W+W|\le K^2 M`$ gives the claim. Otherwise the lower intersection bound gives $K\ge M^\delta$.

Counting only those starting points in $D$ whose whole trajectory through step $m$ stays in $D$ also gives an equivalent test. The upper direction follows by inclusion. If statement 1 fails, the small-doubling hypothesis holds eventually at reductions of each fixed unit of sufficiently small log measure by the packing estimate. The lower bound on the number of starts uses $`W_{n-m}\subset D`$ with all these iterates in $D$, taking $`h<\min(\delta,1/2)\ln2`$ in (3).

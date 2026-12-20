# Removing common pairs at the square of the factorial crossing

## A fixed multiple suffices

Let $p$ be an $n$-bit prime and let $x$ have order at least $n$. Put $m=\lfloor n/2\rfloor$. Take two lists of $h$ indices in $[0,m)$, allowing repetitions, and let $A_h$ count the ordered pairs whose sums of powers of $x$ agree. Write $P_h$ for the fraction of these pairs with no index in common. Put

~~~math
       q=\min\{j\ge1:(2j)^{2j}A_j\ge (2j)!\,m^{2j}\},
       \qquad T=q^2/m .
~~~

**Theorem.** Uniform exponential growth of ordinary subset sums is equivalent to the existence of absolute constants $K>2,\delta>0$ such that, at every sufficiently large eligible input,

~~~math
   \boxed{\displaystyle
     P_h\le\exp(-2h/K),\qquad
      h=\min\{\lfloor\delta m\rfloor,\lceil K T\rceil\}.}             \tag{1}
~~~

This replaces the [arbitrarily slowly growing multiplier](an-exponential-bound-for-disjoint-lists-at-every-prime.md#one-shorter-length-is-enough) by one constant. The rate and the multiplier are coupled. The numerator $2$ in the rate may be replaced by any fixed number greater than one.

Indeed if growth fails then on the [sequence at the shorter crossing](an-exponential-bound-for-disjoint-lists-at-every-prime.md#where-the-exponential-bound-would-break-down), $q\to\infty$, $q/m\to0$, $T\to\infty$, and we will show

~~~math
      \boxed{\displaystyle
           -\ln P_h\le (1+o(1))T
        \qquad\left(\frac{T}{\ln(m/q)}\le h\le q\right).}             \tag{2}
~~~

The constant is sharp on this interval by the [mass at zero](how-rare-are-disjoint-lists-in-an-equal-sum.md#recovering-the-mass-at-zero) at $h=q$. At $h=\lceil KT\rceil$ the bound contradicts (1). Conversely under uniform growth, the [full sparse range test](how-rare-are-disjoint-lists-in-an-equal-sum.md#a-test-on-the-entire-sparse-range) gives (1) on choosing $K$ large enough.

In particular it suffices to prove $P_{\lceil T\rceil}\le\exp(-(1+\epsilon)\lceil T\rceil)$ for some fixed $\epsilon>0$ whenever $q\le\delta m$ for a fixed $\delta>0$. The [existing upper bound](an-exponential-bound-for-disjoint-lists-at-every-prime.md#where-the-exponential-bound-would-break-down) gives any fixed exponential rate on the sequence in (2) through a sufficiently small constant times $T/\ln^{2/3}(m/q)$, by taking the constant small in its estimate (2) at the lifting unit. Reaching $\lceil T\rceil$ at the indicated rate remains open.

## A formula using only unrestricted counts

Set $A_0=1$, $a_j=A_j/(j!)^2$, $B_j=A_j/A_{j-1}$ and

~~~math
             u_j=m\frac{a_{j-1}}{a_j}=\frac{m j^2}{B_j}.
~~~

In the range of (2) the sharper formula is

~~~math
 \boxed{\displaystyle
 -\ln P_h=
     \max_{0\le l\le 2T}\ln\left(\frac{a_h m^l}{l!\,a_{h+l}}\right)
       +o(T)
     =\max_{0\le l\le2T}\ln\left(\frac{\prod_{i=1}^l u_{h+i}}{l!}\right)
       +o(T).}                                                       \tag{3}
~~~

The maxima run over integers. In particular $-\ln P_h$ is nondecreasing up to $o(T)$ uniformly over this range. We prove the formula by deleting every possible opposite pair at each position of a longer return, keeping the few remaining slots needed to meet the prescribed length in a separate interval.

### Two counting inequalities

Allow arbitrary elements of an abelian group at the $m$ positions. Let $b_j=a_j P_j$. A returning table of length $k$ records the multiplicities $r_i,s_i$ in the two lists. It has weight $\prod_i 1/(r_i!s_i!)$, so its total weight over tables is $a_k$. Under the uniform returning pair let $C=\sum_i\min(r_i,s_i)$ be the number of opposite pairs that can be removed. For $0\le j\le k$,

~~~math
        b_{k-j}\binom{m-2(k-j)}{j}
                 \le a_k\Pr(C=j)\le b_{k-j}\frac{m^j}{j!} .          \tag{4}
~~~

Interpret the first bound as zero when there are too few sites. For the lower bound take any residual disjoint table at length $k-j$ and add a single matched pair at each of $j$ distinct empty positions. The original table and added sites can be recovered by removal and the weight is unchanged. For the upper bound, adding $l_i$ pairs at site $i$ costs a weight ratio at most $1/l_i!$. Sum over $\sum_i l_i=j$ by the multinomial theorem.

Taking $k=h+l$, $j=l$ in (4) gives the lower bound in (3) since uniformly over these lengths

~~~math
           \binom{m-2h}{l}
               \ge\frac{m^l}{l!}\exp(-O(l(h+l)/m))
               =\frac{m^l}{l!}\exp(-o(T)).
~~~

The other direction needs concentration of $C$ and a way to make the residual length exact.

### Smooth variation on both intervals

On the chosen sequence let $H\to0$ be the log measure of the lifting unit and $d\le\sqrt n$ its degree. We have $H\gg1/\ln^3(2n)$, $q\sim mH/2$ and $T\sim mH^2/4$. Put $\eta=H^{1/8}$, reserve the last $w=\lceil 4\eta T/H\rceil$ positions and set $m'=m-w$. Write $a_j(v),b_j(v),u_j(v),B_j(v)$ for the counts and ratios with width $v=m$ or $m'$, using $v$ in place of $m$ also in $u_j(v)$.

Use the [smooth rate (3) and (4)](halving-a-cayley-return-by-exchanging-two-prefixes.md#recovering-a-smooth-rate-with-a-finite-error). All returns in these ranges agree with the native ones since a nonzero difference has log absolute norm at most $d\ln(4m)+mH=o(n)$. Put $f(s)=\Phi(s)-2s(\ln s-1)$ in that notation. For $\eta T\le j\le q+3T$ we have uniformly

~~~math
  \begin{aligned}
       \ln a_j(v)&=v f(j/v)+O(d\ln(4m)),
       \\ \ln u_j(v)&=\ln v-f'(j/v)+O\left(\sqrt{d\ln(4m)/j}\right),
       \\ 0&\le f'(s)-f'(t)\le 2\ln(t/s)\qquad(0\lt s\lt t).
  \end{aligned}                                                       \tag{5}
~~~

The first line uses Stirling and the second uses the moment ratio at $j-1$, changing the argument by one step by the derivative bound. The ratio error is $o(H^a)$ for every fixed $a>0$. On this range $f'(s)>0$ for sufficiently large inputs. Indeed it is decreasing and at $s=H$ the [limit of the walk derivative](halving-a-cayley-return-by-exchanging-two-prefixes.md#the-first-crossing-at-all-lengths) gives $\Phi'(H)=o(1)$. We also have $f(s)\le2s(1-\ln s)$ as $\Phi\le0$.

Thus $u_j(m)$ is nondecreasing up to a factor $1+o(1)$. At $j=q$, $u_q(m)\sim T$ since $B_q/m^2\to1$ by the [walk increment limit (4)](the-least-overlap-and-the-upper-tail-for-two-lists-with-equal-sums.md#finding-the-minimizing-length). For $q\le j\le q+3T$ the change in $f'$ is $o(1)$. Replacing $m$ by $m'$ changes $\ln u_j$ by $o(1)$ as well. We obtain

~~~math
       u_j(v)\le (1+o(1))T,\qquad
       \ln a_j(m)-\ln a_j(m')\le o(T).                               \tag{6}
~~~

For the second estimate, the leading difference is at most $w f(j/m)\ll wH\ln(e/H)=o(T)$ by monotonicity of $f$. The first estimate gives (2) from (3) by the exponential series. The same monotonicity of the $u_j$ also gives the claimed approximate monotonicity in (3) because all products there have at most $2T$ factors.

### Choosing the longer return

Work at width $v=m'$ and take any $2\eta T\le k\le q+2T$. We have, uniformly,

~~~math
          \Pr\big(|C-u_k(v)|>\eta T/4\big)=o(1).                      \tag{7}
~~~

To verify it put $N=\sum_i r_i s_i$ and let $L$ count the indices with $r_i s_i>0$. Then $L\le C\le N$ and $\mathbb E N=u_k(v)$ by marking two slots. Restricting the marked index to positions empty in the residual lists gives $\mathbb E L\ge (1-2k/v)u_k(v)$. Also marking two distinct common indices gives

~~~math
        \mathbb E[L(L-1)]
              \le u_k(v)^2\left(1-\frac1k\right)^2
                               \frac{B_k(v)}{B_{k-1}(v)} .
~~~

These are the first two [marked-slot estimates (7)](the-least-overlap-and-the-upper-tail-for-two-lists-with-equal-sums.md#marking-several-common-indices). By (5), $B_k(v)/B_{k-1}(v)=1+o(\eta^2)$. Since $k/v=O(H)$, $u_k(v)=O(T)$ and $1/T=o(\eta^2)$, we have $\mathbb E(L-u_k(v))^2=o(\eta^2 T^2)$ and $\mathbb E(N-L)=o(\eta T)$. This proves (7).

For any prescribed $h$ in (2), vary $k$ from $\lfloor h-2\eta T\rfloor$ through $\lfloor h+2T\rfloor$. The values $k-u_k(m')$ start below $h-\eta T$ and end above it by (6). Their successive differences are $o(\eta T)$ by (5) and (6). Thus at some integer $k$ the value is within $\eta T/4$ of $h-\eta T$. By (7) we can choose $j$ with probability at least $1/(2(k+1))$ for $C=j$ and

~~~math
             \eta T/2\le l_0:=h-k+j\le 3\eta T/2 .
~~~

Apply the upper estimate of (4) at width $m'$ and (6) to conclude

~~~math
             b_{k-j}(m')\ge a_k(m) j! m^{-j}\exp(-o(T)).               \tag{8}
~~~

The logarithm of $2(k+1)$ is negligible here.

### Filling the last slots

There is a disjoint pair of $l_0$-sets with equal sums on the reserved interval. Indeed translation preserves the equality, and the log number of binary sums on those $w$ consecutive sites is at most $wH+d\ln(3w)=O(l_0)$ by the [norm estimate](the-two-endpoints-of-a-positive-cayley-return.md#a-balanced-exponential-integral). Since $l_0/w=O(H)$, the [fixed-distance bound (1)](../2026-12-16/packing-balanced-collisions-of-one-prescribed-sparse-arity.md) gives a positive disjoint count. In that bound the negative error is $(C_0l_0/w)^{l_0}=\exp(-\omega(l_0))$, while the positive term is at least $\exp(-O(l_0))$. Here $\omega(l_0)/l_0\to\infty$.

The extra table has weight one, so appending it gives $b_h(m)\ge b_{k-j}(m')$. Put $l=k-h$. If $l\ge0$ then $j=l+l_0$ and

~~~math
        j!m^{-j}\ge l!m^{-l}\cdot l_0!m^{-l_0}
                           \ge l!m^{-l}\exp(-o(T))
~~~

because $l_0\ln(em/l_0)=O(\eta T\ln(e/H))=o(T)$. Thus (8) proves the upper estimate in (3). If $l<0$, then $j\le l_0$ and $h-k\le l_0$. The same bound gives $j!m^{-j}\ge e^{-o(T)}$, and $\ln(a_h/a_k)=o(T)$ follows from (5) since $0<f'(s)\le-2\ln s$ by $\Phi'\le0$. In this case the zero term of the maximum suffices. This completes (3) including every integer length in (2).

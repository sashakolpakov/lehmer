# A strict saving before the matching threshold

Let $p$ be prime of bit length $n$ and let $x$ have multiplicative order at least $n$ modulo $p$. Take the subset sums $A$ of $1,x,\ldots,x^{n-1}$ and write $mA$ for a sum of $m$ copies of $A$. Define

~~~math
         \delta(v)=\left(\frac{\ln v}{v}\right)^{3/4}.
~~~

**Theorem.** There is an absolute $\gamma>0$ such that at every sufficiently large eligible input, for

~~~math
      m=\left\lfloor\frac{n}{\ln n}
                  \big(1-\gamma\delta(\ln n)\big)\right\rfloor
~~~

there is an integer $j$ with

~~~math
      \boxed{\displaystyle
           m-\lceil m/\ln m\rceil\le j\lt m,\qquad
                    |(j+1)A|<2|jA| .}                                 \tag{1}
~~~

In particular the [two-neighbor assignment](two-disjoint-choices-after-adding-one-copy.md#a-finite-graph-question) is impossible at $m$. The subset $Y=jA$ already obstructs it.

The proof gives a saving from the same constant for three counts. Put $L=\ln b$ for an integer $b\ge2$, and write

~~~math
 \begin{aligned}
     \kappa_b&=\min_{\varnothing\ne Y\subseteq bA}\frac{|Y+A|}{|Y|},
     \\ K_b&=\frac{|2bA|}{|bA|},\qquad
     \mathcal A_b(G)=\sum_{i\ge1}\frac{i}{b}e^{-i/b}
                                  \ln\frac{|(i+1)A|}{|iA|}.
 \end{aligned}
~~~

For $L\ge(\ln n)/2$ and sufficiently large $n$, with some absolute $c>0$,

~~~math
 \boxed{\displaystyle
   \frac{L}{n}\max\left\{b\ln\kappa_b,\ \log_2 K_b,\ \mathcal A_b(G)\right\}
                      \le\ln2-c\delta(L).}                            \tag{2}
~~~

In fact (2) holds throughout $L\ln L\ge C(1+\ln\ln(3n))^2$ for a sufficiently large absolute $C$. The saving beats the error from passing between nearby scales. It still tends to zero. Replacing it by a fixed positive constant, even for one of the three quantities at $b=n$, is equivalent to uniform exponential growth.

## The dimension that can survive to a large scale

In the lattice of integer relations on the $n$ powers put

~~~math
       B_t(n)=\min_M\big(\ln\det M+t(n-\mathop{\mathrm{rank}} M)\big),
                    \qquad r(t)=B'_+(t).
~~~

Here $\det M$ is the Euclidean covolume in the span, $\det 0=1$, and $r(t)$ is the codimension of a greatest-rank minimizer. We first show, for any fixed $a>0$ and $t\ge a\ln n$,

~~~math
            \boxed{\displaystyle
                 t r(t)\le\ln p-c_a n\delta(t).}                       \tag{3}
~~~

There is nothing to prove if $t r(t)<0.9\ln p$. Otherwise $r(t)>0$ and $B_t(n)<\ln p$ because the full lattice could not tie. For large $n$ also $B_t(n)<nt/2$. Use the [equal codimension argument at (6)](one-coefficient-of-the-cayley-distance-polynomial-at-linear-radius.md#charging-the-degree-at-the-same-prime). It gives a width $w$ and a primitive polynomial $F$ such that, writing $D$ for the common codimension and $N=w-D$,

~~~math
   n-w\le D,\qquad r(t)\le D\le\frac{\ln p}{t},\qquad
   \ln T_F(N)+Dt=B_t(w)\le B_t(n)<\ln p.                              \tag{4}
~~~

Here $T_F(N)$ is the Euclidean volume of the first $N$ coefficient shifts of $F$. The optimizing lattice at width $w$ consists of those shifts and their integer combinations. The span uses both ends of the word by the [padding argument](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans), so $\deg F=D$ and $F(0)\ne0$. Indeed if an end were missing, shifting the entire nonzero span toward it would keep it in itself by the minimizing property under the isometry, contradicting the extreme occupied coordinate.

Since $D\asymp n/t$ and $N=n-O(D)$, Jensen's inequality and (4) give

~~~math
         \ln M(F)\le \frac{\ln p-Dt}{N}
                          \le (0.1+o(1))\ln2 .
~~~

Thus $F$ has extreme coefficients of modulus one. Choose it monic. It vanishes at $x$ modulo $p$. Any monic irreducible factor $P$ vanishing there is nontorsion, since the cyclotomic alternative in the cited argument would give $\ln T_F(N)\ge N(\ln2)/3$. Write $d=\deg P$ and $H=\ln M(P)$.

We need a lower bound on $d$, since $F$ may have many unrelated factors. The trial lattice of **all** multiples of $P$ at width $w$ gives

~~~math
     (w-D)H+Dt
           \le B_t(w)\le dt+(w-1)H+\tfrac d2\ln w .
~~~

For the upper bound, the orthogonal complement of the shifts of $P$ has a basis of the evaluation rows at its $d$ roots. The squared volume of those rows is $`|\mathop{\mathrm{disc}}P|\,T_P(w-d)^2`$. Indeed complementary minors of the two bases are proportional up to signs, with proportionality constant given by the Vandermonde minor on the first $d$ columns and the unit triangular minor on the remaining columns. Sum their squared absolute values. Hadamard's inequality on the evaluation rows and $`|\mathop{\mathrm{disc}}P|\ge1`$ prove the bound. Hence

~~~math
          d\ge D\,\frac{t-H}{t+\frac12\ln w}\gg_a D.               \tag{5}
~~~

Now use the [fourth-root determinant bound (2)](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md) on $F$, which permits all its extra factors and repetitions. We have $N/d\asymp_a t$, so

~~~math
     D+\ln T_F(N)
       \gg d(N/d)^{1/4}\big(\ln(N/d)\big)^{3/4}
       \gg_a n\delta(t).
~~~

The additive $D=O(n/t)$ is negligible. Substitution in (4) proves (3). A [random deletion argument](randomly-removing-factors-from-an-optimal-relation.md) sharpens (5) to $d/D\to1$ for near equality when $t/\ln n$ stays above $1/2$ by a fixed margin.

## Extending the range of scales

Here is a second proof of (3) when $t\ln t\ge C_1(1+\ln\ln(3n))^2$ with sufficiently large absolute $C_1$ and $t\le\ln n$. It uses a different result on short polynomials to avoid the loss of $\ln w$ in (5).

Assume again $t r(t)\ge0.9\ln p$ and use (4). Put $S=\ln|A|$ and $R=n/S$. The [unit cell and projected volume bounds (5)–(6)](the-largest-doubling-of-repeated-ordinary-subset-sums.md#one-lattice-for-the-full-doubling) at width $w$, then the at most $D$ remaining positions, give

~~~math
     S\le\ln T_F(N)+2D\ln2+\tfrac12\ln\binom wD
       \le\ln T_F(N)+O(n(\ln t)/t).
~~~

It suffices to show $S\gg n\delta(t)$. Assume $R\ge1/\delta(t)$. Then $R^{2/3}\ln R\gg\sqrt{t\ln t}$, so the hypothesis of the [polynomial extraction theorem (2) in range (10)](../2026-12-19/sorting-the-prime-strides-before-counting-their-common-targets.md#a-wider-range-using-the-abelian-subfields) holds by the choice of $C_1$. We obtain a monic integer polynomial $U$ vanishing at the same multiplier with

~~~math
          \deg U\ll \frac{S}{R^{1/3}\ln R},
                   \qquad \ln T_U(n)\ll S .
~~~

Test the shifts of $U$ at width $n$ in $B_t(n)$, using monotonicity of volume in the number of monic shifts. It follows that

~~~math
      n\ll B_t(n)\ll S\left(1+\frac{t}{R^{1/3}\ln R}\right).
~~~

Thus $R^{4/3}\ln R\ll t$. Since $\ln R\gg\ln t$, this proves the required lower bound on $S$ and consequently (3) in the extended range.

## Recovering the saving in actual counts

Use $t=L-10\ln L$. We record a slightly more accurate estimate than is needed for the limiting constants. For integers $b/L^4\le u<v$,

~~~math
       \ln\frac{|vA|}{|uA|}
          \le r(t)\ln(v/u)+O(n/L^5).                                  \tag{6}
~~~

To check this, let $M$ minimize at $t$ with greatest rank and let $U$ denote the projected volume from the [proof for the fibers](the-largest-doubling-of-repeated-ordinary-subset-sums.md#a-small-exceptional-set-of-coordinates-in-each-fiber). Its upper bound gives $|vA|\le(\det M)U(v+1)$. For the lower bound at $u$, take a vector $X$ uniform modulo $M$ in its span with the same coordinate tails at scale $s=e^t=b/L^{10}$. Keep the projection of the cube of side $u(1-L^{-4})$ and use truncation level $z=u/(4L^4)\ge s L^2/4$. Truncating each coordinate by an integer error as in that proof costs expected total one-norm at most $O(ns e^{-c L^4})$. Except with probability $O(b^{-4})$ the total is at most $n b^{-4}$. All retained translates together cost $\exp(O(n b^{-4} L))$ in multiplicity. After truncation each coordinate of the fiber vector has modulus at most $z+1$, within the available margin. We obtain

~~~math
     \ln |uA|\ge\ln\det M+\ln U(u(1-L^{-4}))-O(n b^{-4} L).
~~~

Now use $U(\lambda y)\le\lambda^{r(t)}U(y)$ for $\lambda\ge1$ and $r(t)\ll n/L$. This proves (6).

Take $k=\lceil b/L\rceil$ and $u=b-k,v=b$. At least one $j\in[u,b)$ satisfies

~~~math
      b\ln\kappa_b
         \le b\ln\frac{|(j+1)A|}{|jA|}
         \le \frac bk \ln\frac{|bA|}{|(b-k)A|}
         \le r(t)+O(n/L^2).                                           \tag{7}
~~~

For $K_b$ take $u=b,v=2b$ in (6). For $\mathcal A_b(G)$ integrate (6) over the upper level sets of $(i/b)e^{-i/b}$ on $i\ge b/L^4$, using $\ln(v/u)\le\sum_{i=u}^{v-1}1/i$. The main term is at most $r(t)$ by geometric summation. The excluded terms cost at most $(\ln p)/L^4$ by telescoping. This is the [interval argument for the Abel average](a-sharp-abel-average-for-repeated-ordinary-sums.md#an-interval-estimate-and-the-abel-average).

By (3), $Lr(t)\le\ln p-c' n\delta(L)$, since $(\ln L)/L=o(\delta(L))$. This proves (2), also with the individual ratio from (7) in place of $\kappa_b$.

Finally take $b=m$ as in (1). We have

~~~math
      \frac{m\ln m}n=1-\gamma\delta(\ln n)+o(\delta(\ln n)),\qquad
              \delta(\ln m)\sim\delta(\ln n).
~~~

Choosing $\gamma$ sufficiently small gives the strict inequality in (1) by (7).

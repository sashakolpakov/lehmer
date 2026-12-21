# Three binary collision counts and one extra ordinary collision

## A comparison at two lengths in the same prime cycle

Let $k\ge2$, $j\ge1$ and $m=kj$. Take an odd prime $p$ of bit length $n\ge m$ and $x$ of order at least $n$ in its multiplicative group. For two independent fair binary polynomials $f,g$ of the specified length, starting at the constant term, compute in $\mathbb F_p[T]$

~~~math
    \begin{aligned}
         U&=\Pr\{f(x)=g(x)\text{ at length }j\},
         \\ V&=\Pr\{f(x)=g(x)\text{ at length }m\},
         \\ W&=\Pr\{(T-x)^k\mid f-g\text{ at length }m\}.
    \end{aligned}
~~~

Include identical pairs throughout. Splitting into $k$ blocks shows $U^k\le V$. Impose one additional condition on the **ordinary** collisions,

~~~math
                            U^{k^2}\ge V^{k+1}.                        \tag{1}
~~~

The following upper bound on the required exponent holds uniformly, with natural logarithms. For large $k$ write $\eta_k=(1+\ln\ln\ln k)/\ln k$.

**Theorem.** There is an absolute constant $C$ such that for every sufficiently large $k$ at all these inputs,

~~~math
                 U^{k^2}\ge V^{k+1}
                \quad\Longrightarrow\quad
                       W\ge V^{k+1+C\eta_k}.                          \tag{2}
~~~

Uniform exponential growth is equivalent to improving $1+C\eta_k$ to $1-\delta$ for **any one fixed** $0<\delta<1$ of one's choice, at all sufficiently large powers of two $k$ and all the inputs above. In fact, if growth fails, then for every fixed $0<\theta<1$ there are arbitrarily large powers of two $k$ with examples satisfying (1) and

~~~math
       \boxed{\displaystyle
          U^{k^2}=V^{k+\theta+o(1)},\qquad
                W=V^{k+\theta+o(1)}.}                                \tag{3}
~~~

Thus the question concerns the last unit of the exponent. At $k$ the benchmark is $k$ independent ordinary collisions of long words. At $k+1$ the benchmark has one more ordinary collision. The fixed saving is open.

## An unconditional bound in terms of the two ordinary counts

Write $a=-\ln U$, $b=-\ln V$, $w=-\ln W$, and put

~~~math
                  \gamma=\frac{k^2 a-kb}{b} .
~~~

The first fair bit gives $b>0$. The block inequality and (1) read $0\le\gamma\le1$. We will prove the sharper comparison

~~~math
                   w\le kb+(1+O(\eta_k))\gamma b
                                  +O(e^{-c k} b)                      \tag{4}
~~~

with absolute constants, including $c>0$.

If $b/m\ge(\ln2)/k$, identical pairs give $w\le m\ln2\le kb$. Otherwise

~~~math
               t=a/j=(1+\gamma/k)b/m\le 2(\ln2)/k.
~~~

Apply [the quadratic estimate (1) and shorter width comparison (3)](a-quadratic-bound-for-the-cost-of-binary-collisions-at-every-order.md#localizing-a-strict-collision-deficit) at length $j$. There is a monic unit polynomial $F$ of degree $D<j$ vanishing at $x$ modulo $p$. Put $H=\ln M(F)$ and $X=E_F(j-D)$, where $E_F(s)$ is the log volume of its first $s$ coefficient shifts minus $sH$. With $L=\ln(1/t)$ we have

~~~math
    \begin{aligned}
          H&\ll t,\qquad DL\ll X,
          \\ a&=jH+X+O(\eta_k X+ jH e^{-c_0/H}),
          \\ w&\le k mH+k^2(X+O(D)).
    \end{aligned}                                                     \tag{5}
~~~

Here $(1+\ln\ln L)/L=O(\eta_k)$ by monotonicity for large $L$.

The same $F$ supplies an upper bound for the long ordinary count. Indeed the residue modulo $F$ determines the value at $x$. The [entropy upper bound](a-quadratic-bound-for-the-cost-of-binary-collisions-at-every-order.md#all-orders-from-one-polynomial) and [width comparison (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) give

~~~math
          b\le mH+E_F(m-D)+O(D)\le mH+O(X).
~~~

For the second inequality, $a\ge\ln2$ so that $j\ge(\ln2)/t$. By (5), $X=O(a)$ for small $t$ and $D\ll jt/L$. Hence $\ln((j-D)/D)\gg L$, while $\ln((m-D)/(j-D))\le\ln(2k)=O(L)$. This keeps the width loss bounded by a constant times $X$.

Subtract the upper bound for $b$ from $ka$ in (5). We obtain

~~~math
              \gamma b=k(ka-b)\ge
                   (1-O(\eta_k))k^2 X-O(kmH e^{-c_0/H}).
~~~

Here $mH\ll b$ and $H\ll1/k$. Consequently $k^2X\ll\gamma b+e^{-c k}b$ for some absolute $c>0$. Subtracting $k^2 a$ from the upper bound for $w$ in (5) now proves (4), and thus (2).

## Why a fixed saving suffices

Under uniform growth there is $c_1>0$ with at least $e^{c_1 n}$ distinct binary sums on the first $n$ powers at all sufficiently large eligible inputs. By splitting into pieces of length at most $m$, the log count at length $m$ is at least $c_1m/2$. The [binary atom comparison (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) gives $b\ge c_1m/192$. Hence eventually $w\le kb$ by identical pairs, even without (1).

Under failure use the [regular polynomial and choice of length](a-quantitative-test-for-binary-collisions-at-growing-orders.md#choosing-the-degree-and-length) from the growing order test. Write $d=\deg P$, $H=\ln M(P)\to0$, $L=\ln(1/H)$ and let $k$ be the largest power of two at most $\epsilon/(HL)$, with $\epsilon$ as small as required there. Take

~~~math
          j=\min\{s\ge1:E_P(s)\le \theta sH/k\},
          \qquad m=kj,\qquad X=mH .
~~~

Thus $k\asymp1/(HL)$. The choice there used a floor and $\theta=1$. We give the effects of the changes. The same embedding and two-block bounds show

~~~math
           d k/H\ll_\theta j\ll_\theta d k\ln d/H,\qquad
           E_P(j)\sim\theta X/k^2,\qquad d=o(X/k^2).
~~~

Here the middle estimate follows from monotonicity at the first crossing. For the last estimate put $l=\lfloor H^{-1/2}\rfloor$. The [disjoint blocks bound](../2026-12-18/a-quadratic-cost-for-repeated-roots-in-binary-return-lattices.md#iteration-with-several-marked-roots) at width $ld$ gives $E_P(j)\ge E_P((l-1)d)\ge(d/2)\ln l-(l-1)dH\gg dL$. In particular $m\le d(\ln d)^{20}$ eventually. The width comparison gives $E_P(m)=O_\theta(X/k^2)$. All the following counts are first computed over the integers with the reading modulo $P$ or $P^k$.

For the long word the [simultaneous count proof (5)–(7)](a-quantitative-test-for-binary-collisions-at-growing-orders.md#the-simultaneous-collision-count) gives

~~~math
              b=mH+O_\theta(X/k^2),\qquad
                  w=kmH+(\theta+o(1))X .                             \tag{6}
~~~

Indeed at $v\sim m$ the power excess is $E_{P^k}(v)\sim k^2 E_P(j)\sim\theta X$. The exponential error remains $o(X)$ since $kH\le\epsilon/L$. An additional nontorsion factor in the multiple supplied by (7) there costs at least $(1-o(1))X$, which exceeds the whole required excess. If only cyclotomic factors are added, (4) there preserves it up to $o(X)$. At order one, the upper bound for $b$ uses $E_P(m)=O_\theta(X/k^2)$, while the lower bound is $mH-O(mH e^{-c'/H})$ by (7) there.

We need greater precision on the short word. Put $Z=E_P(j)\sim\theta X/k^2$. We have

~~~math
                        a=jH+(1+o(1))Z .                              \tag{7}
~~~

The upper bound is the projected entropy bound and $d=o(Z)$. For the lower bound, apply (7) of the growing order proof at width $j$ to $P$. Its exponential error is $O(jH e^{-c'/H})=o(Z)$, since $Z\asymp_\theta jH/k$. Its multiple $F$ of $P$ has degree $D=o(Z)$, excess at $j-D$ of size $O(Z)$ and $j(H_F-H)\le(1+o(1))Z$. There can be no extra nontorsion factor by the degree choice. Since $E_P(j-D)\sim Z$ by the width comparison, the [cyclotomic estimate (4)](a-quantitative-test-for-binary-collisions-at-growing-orders.md#a-uniform-estimate-at-a-polynomial-power) gives (7).

Now $k^2a-kb=(\theta+o(1))X$ and $w-kb=(\theta+o(1))X$, while $b\sim X$. By the [finite table argument](the-radius-of-the-series-of-minimum-collision-ratios.md#computing-the-minimum-with-finitely-many-polynomials) one prime and one multiplier preserve these counts exactly, using zero padding for the short differences. This gives (3) and also (1) eventually since $\theta<1$. For a proposed saving $\delta$ take $1-\delta<\theta<1$ to contradict that saving.

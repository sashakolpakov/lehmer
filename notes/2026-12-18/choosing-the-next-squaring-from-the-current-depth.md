# Choosing the next squaring from the current depth

The square root Abel bound can be attained at a multiplier that also satisfies the logarithmically stronger ordinary bound. There is an extra factor throughout the range between the first reading and the square root scale. The proof uses different lengths of the overlapping arithmetic progressions at different indices.

## Statement in finite cyclic groups

Let $p$ be sufficiently large, $n=\lceil\log_2p\rceil$, $L=\ln\ln n$ and let $x$ have order at least $n$ modulo $p$. Put $m=\lceil4\log_2\ln n\rceil$. Use the fixed list

~~~math
       q=2^j\quad\text{or}\quad q=2^j\ell^a,\qquad
          0\le j\le m,\quad 1\le a\le3,\quad
             16\ln n\le\ell\le32\ln n,\quad \ell\text{ prime}.
~~~

For an integer $z$ and $t\ge1$ let $Y_t(z)$ be the number of distinct sums of subsets of the first $n$ powers $1,z,\ldots,z^{n-1}$ in $C_{p^t}$. Put $s_t(z)=\ln Y_t(z)/(n\ln2)$.

**Theorem.** Some $q$ on this list gives $y=x^q$ of order at least $n$ such that for a proportion $1-o(1)$ of the $p^2$ lifts $1\le z<p^3$ of $y$, both estimates hold simultaneously,

~~~math
  \boxed{\begin{aligned}
      s_t(z)&\gg\frac{t^2}{L}\ln\left(1+\frac L{t^2}\right)
                                       &&(t=1,2,\ldots),
      \\ \sum_{t\ge1}(1-s_t(z))&\ll \sqrt L . &&
  \end{aligned}}                                                       \tag{1}
~~~

In particular the ordinary reading in $C_p$ at **this very multiplier** has log support $\gg n(\ln L)/L$. At depth $\lceil\sqrt L\rceil$ the support is exponential in $n$ with a positive absolute exponent. The bounds still allow the ordinary exponent to tend to zero.

The proof first gives (1) for the joint readings of a binary polynomial modulo $\mathfrak m_y^t$, where $\mathfrak m_y=(p,X-z)$. Use $s_t^{\rm loc}(y)$ for these normalized log counts. By the [Tauberian comparison (9)](a-square-root-abel-bound-on-a-short-list-of-powered-multipliers.md#a-tauberian-estimate-at-every-individual-depth), the first line of (1) also bounds the generating polynomial of the increments from below at $e^{-1/t}$ up to an absolute factor, in either formulation.

## Two reasons an index can fail

Write $U=\sqrt L$. Choose $A$ sufficiently large and $\epsilon>0$ sufficiently small, both absolute. At a multiplier $y$ of order at least $n$, require both the [slope condition (3)](a-square-root-abel-bound-on-a-short-list-of-powered-multipliers.md#a-slope-condition-and-the-polynomial-it-supplies) with this $A$ and the inequalities

~~~math
      s_t^{\rm loc}(y)\ge \epsilon \frac{t^2}L(1+\ln(U/t))
                                      \qquad(1\le t\le U).             \tag{2}
~~~

The slope condition means $t\le AU(1+\lambda_t)$ whenever the least log covolume per rank $\lambda_t$ in the width-$`n`$ kernel of the joint reading is at most $L$, for $1\le t\le n$. By the Abel bound and (2) these requirements suffice for the local version of (1). For $t>U$ one can just use monotonicity from $\lfloor U\rfloor$.

Suppose a multiplier fails at least one requirement. Write $D_F(k)$ for the log covolume of the first $k$ shifts of $F$, and $\nu_y$ for order at $\mathfrak m_y$. We associate a depth $t$, a polynomial $F$, a length parameter $v$ and a positive integer step $h$.

* If the slope condition fails, use a witnessing depth $t>AU(1+\lambda_t)$ and take $v=U$, $h=1$. The [slope polynomial (4)–(5)](a-square-root-abel-bound-on-a-short-list-of-powered-multipliers.md#a-slope-condition-and-the-polynomial-it-supplies) is primitive with nonzero constant term and satisfies

~~~math
       \deg F\lt n,\quad \ln M(F)\le L,\quad \nu_y(F)\ge t/2,\quad
                     D_F(n)\le3n\lambda_t .
~~~

Its cyclotomic part contributes $O(\sqrt{\lambda_t L})\ll t/A$ to $\nu_y(F)$.

* Otherwise choose a failure of (2). Take $v=t$, $h=1+\lfloor\log_2(U/t)\rfloor$ and $b=s_t^{\rm loc}(y)\ll\epsilon h t^2/L$. Then $b\ll\epsilon$ and by the [small-support construction in (9)](a-square-root-abel-bound-on-a-short-list-of-powered-multipliers.md#a-tauberian-estimate-at-every-individual-depth) there is a monic integer polynomial $F$ with unit constant term and

~~~math
       \nu_y(F)\ge t,\qquad
                \deg F+D_F(n)\ll nb,\qquad \ln M(F)\ll b .
~~~

It has no marked cyclotomic factor. Indeed such a factor would have order at least $n$, and the first $n-\deg F$ shifts of $F$ would give relations on distinct roots of unity of log covolume per rank $O(b)$, contrary to the [cycle inequality (2)](the-exact-lattice-cost-of-a-cycle-and-strict-increases-at-every-order.md#the-full-cycle).

Both failures are impossible at orders between $n$ and $2n$. For the first use the [order-drop argument](a-square-root-abel-bound-on-a-short-list-of-powered-multipliers.md#before-a-drop-in-order). For the second use the [ordinary cycle bound](the-exact-lattice-cost-of-a-cycle-and-strict-increases-at-every-order.md#an-ordinary-prime-field-estimate-with-no-totient-condition) and $s_t^{\rm loc}\ge s_1^{\rm loc}$.

## Paying for the jumps

Suppose that a whole block $y_j=w^{2^j}$, $0\le j\le m$, starting at order at least $n$, has no multiplier of order at least $n$ meeting both requirements. By the last paragraph all orders in this block stay at least $n$. Start at $j=0$. At a visited index select $t_j,F_j,v_j,h_j$ as above. Move to

~~~math
                          j'=\min(m,j+h_j)
~~~

until reaching $m$, and make a final selection there too. The sum of $h_j$ over the visited indices is at most $m+2(1+\log_2 U)=O(L)$ since only the last jump can be shortened.

Let $T$ be the largest selected depth. For each visited index define

~~~math
    a_j=\lceil 2T/t_j\rceil,\quad P_j=F_j^{a_j},\quad
         d_j=\deg P_j,\quad W_j=\lceil 32 nT/v_j\rceil .
~~~

Then

~~~math
   \nu_{y_j}(P_j)\ge T,\qquad d_j\le nT/U,\qquad
   D_{P_j}(W_j-d_j)\ll (\epsilon+A^{-1})\,h_j\, nT^2/L .             \tag{3}
~~~

For a slope failure the degree estimate follows from $t_j>AU$. For a failure at small depth it follows from $d_j\ll nT\epsilon h_j t_j/L$ and $h_j t_j\ll U$.

To see the volume bound, $k_j=\lceil W_j/a_j\rceil\ll nt_j/v_j$. Use the [scaled power estimate (5)](a-common-algebraic-lift-for-two-slow-power-readings-at-one-prime.md#raising-a-polynomial-and-changing-the-width) and split $k_j$ shifts into groups of size at most $n$. This gives

~~~math
      D_{P_j}(W_j-d_j)
              \ll \frac{T^2}{t_j^2}
                 \left(\frac{t_j}{v_j}D_{F_j}(n)+\deg F_j\right).
~~~

For a slope failure the right side divided by $nT^2$ is $O(\lambda_{t_j}/(t_j U)+1/t_j^2)=O(1/(AL))$. For a small-depth failure the corresponding bound is $O(b/t_j^2)=O(\epsilon h_j/L)$. This proves (3).

The degrees in (3) are bounded uniformly, but we use all $W_j$ positions of the current block. Consequently

~~~math
       \min\big(\lceil W_j/2^{j'-j}\rceil,W_{j'}\big)
                          \ge 16 nT/U\ge d_j+d_{j'}                  \tag{4}
~~~

since $2^{h_j}\le2U/v_j$. This is the point of choosing the widths separately. The next index may have a completely different depth. Only the present depth determines how far we can jump.

## The same terminal obstruction

Join the fitting shifts of the $P_j$ on the union of the visited progressions $`2^j\{0,\ldots,W_j-1\}`$. Their lattice has log covolume $O((\epsilon+A^{-1})nT^2)$ by (3) and the bound for $\sum h_j$. They all vanish modulo $\mathfrak m_w^T$.

Apply the [saturation argument (7)](a-square-root-abel-bound-on-a-short-list-of-powered-multipliers.md#what-saturation-costs-at-the-last-multiplier). For clarity, restrictions of an annihilating vector extend by the respective recurrences. On sampling by $2^{j'-j}$ the recurrence degree cannot increase. By (4) consecutive extensions agree on enough entries to agree everywhere after sampling. Thus in $P_m$ we may retain only the roots reachable from $P_0$ at every **visited** index, keeping full terminal multiplicities. The fitting shifts of the resulting primitive divisor lie in the saturation. Their images modulo $\mathfrak m_w^T$ give index at least $p^{T^2/8}$ if this divisor has order at most $T/2$ at $y_m$, since $W_m-d_m\ge T$. The volume bound excludes this for large $A$ and small $\epsilon$. At most $O(T/A)$ of its order can come from cyclotomic factors. Thus a marked nontorsion root $\beta=\alpha^{2^m}$ survives, with $F_0(\alpha)=F_m(\beta)=0$.

At both endpoints the original polynomials before raising to powers have degree below $n$ and log measure at most $L$. These are precisely the inputs to [the four-block contradiction (8)](a-square-root-abel-bound-on-a-short-list-of-powered-multipliers.md#excluding-four-unsuccessful-blocks). In particular $\deg\beta\ll n/((\ln n)L^2)$. Starting with $w=x$ and then using $w=x^{\ell^a}$ for the selected prime and $1\le a\le3$ gives a contradiction if all four blocks are unsuccessful. The selected indices inside different blocks need not agree.

This proves the joint version. For [almost all scalar lifts](a-square-root-abel-bound-on-a-short-list-of-powered-multipliers.md#a-single-lift-at-every-depth), the normalized log counts differ by $O(\ln n/n)$ at each depth and by $o(1)$ in total. The individual error is smaller than the minimum of the lower bounds in (1), proving the scalar version too.

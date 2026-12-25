# Counting the starts of progressions instead of all the positions

## A rate depending on the number of progressions

Let $J$ be the union of $t$ disjoint progressions of $m$ integer positions with common step $b\ge1$. Set $N=tm$. Use either a nontorsion algebraic unit $x$ or an odd prime $p$ of bit length $n$ and $x$ of order at least $n$ modulo $p$. In the prime case take $J\subseteq[0,n)$. In both settings define

~~~math
     s=-\frac1N\ln\max_y\Pr\left(\sum_{i\in J}B_i x^i=y\right),
     \quad F(t)=(\ln(2t))^{2/3}(\ln\ln(4t))^{1/3},
     \quad D(v)=\left(\frac{\ln\ln(4v)}{\ln(2v)}\right)^3
~~~

with independent fair bits $B_i$.

**Theorem.** With absolute constants and without any restriction on the gaps between progressions,

~~~math
     \boxed{\displaystyle
               s\gg \max\left\{
                   \min\{1/t,D(m)\},\ D(N)e^{-C F(t)}
                         \right\}.}                                  \tag{1}
~~~

In particular the number of ordinary subset sums is at least $\exp(cND(N)e^{-CF(t)})$. This also works for interleaving progressions. It requires no condition on sums with larger digits.

For example, if the number of sums is at most $(1+t)^{Km}$ for fixed $K$, then as $m\to\infty$,

~~~math
                          t\le(\ln m)^{3+o(1)} .                      \tag{2}
~~~

Indeed $t\ll_K D(N)^{-1} e^{CF(t)}\ln(1+t)$, so for unbounded $t$ we have $\ln t\le (3+o(1))\ln\ln(2N)$, absorbing $o(\ln t)$ on the left. Hence $\ln N\sim\ln m$ and (2) follows. For intervals this improves the [cutoff from a single list of generating shifts](separated-intervals-with-few-sums-have-few-generating-shifts.md#a-lower-bound-independent-of-the-gaps).

The [estimate for arbitrary positions](a-nearly-linear-bound-in-the-rank-for-integer-relations-between-powers.md#an-estimate-independent-of-the-ambient-width) has a loss $\exp(O(F(N)))$. In (1) that loss uses just the number of starts, at the cost of the reciprocal of $D(N)$. Even for one interval this method allows $s\to0$.

## Relations available on every subset

For every subset $E$ of $J$ take a greatest-rank minimizer $M_E$ in the integer kernel of evaluation at $x$ of

~~~math
              \ln\det M_E+\tfrac18(|E|-\mathrm{rank}\,M_E).
~~~

Here determinant denotes Euclidean covolume. Write $U_E$ for its rational span, $d_E$ for the codimension in $\mathbb Q^E$ and $h_E$ for the log covolume of its saturation in $\mathbb Z^E$. We use

~~~math
            M_E\subseteq M_J,\qquad d_E+h_E\le384Ns .                \tag{3}
~~~

For the inclusion pad by zeros and use [nesting at the same price](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans). For the bound, the [binary comparison](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md) gives cost at most $48Ns$ on $J$. Testing the intersection of $M_J$ with $\mathbb Z^E$ gives at most that cost on $E$. Codimension cannot increase and the complementary coordinate projection has integral lattice image, thus covolume at least one. Saturating can only reduce height.

Each $M_E$ has a basis of vectors of norm at most $e^{1/8}N$. In fact every orthogonal quotient of $M_E$ by a primitive sublattice has determinant at most $e^{r/8}$ for quotient rank $r$, by the minimum. Choose a shortest nonzero vector successively in these quotients. It is primitive and has length at most $e^{1/8}\sqrt r$ by Minkowski applied to a cube. Lift it and reduce along the preceding vectors in reverse order. The components along their orthogonalized directions are then bounded by half the corresponding orthogonal lengths. This proves the assertion.

We can take $s\le1/768$, so $U_J$ has dimension at least $N/2$. In the prime case the [lift at price one eighth](a-square-root-bound-on-arbitrary-rows-at-a-large-stride.md#one-lattice-for-all-subsets-at-the-prime) gives a nontorsion unit $\alpha$ at which $U_J$ vanishes. Otherwise put $\alpha=x$. Translating positions by a common integer has no effect on the relations.

If $\deg(\alpha^b)\ge m$, the powers on one progression are independent, so $d_J\ge m$ and (3) gives $s\gg 1/t$. Otherwise group conjugates of $\alpha$ by quotients that are roots of unity. There are at most $\deg(\alpha^b)<m$ classes. By [multiplying within one class](../2026-12-22/no-short-relations-between-distinct-lines-of-small-measure.md#passing-to-the-reduced-degree) one gets a nontorsion unit of the same log Mahler measure and degree less than $m$. The [one-variable estimate](../2026-12-22/a-mahler-bound-in-one-variable-with-unrestricted-coefficients.md) gives $\ln M(\alpha)\gg D(m)$. Here and below the ratio $\ln u/u$ decreases for $u\ge e$ and bounded small arguments are covered by absolute constants. Every integral row of $U_J$ gives a relation polynomial divisible by the minimal polynomial of $\alpha$ after translation. The [orthogonalization argument for (4)](a-hypersurface-of-controlled-measure-for-any-list-of-powers.md#a-model-that-preserves-the-relations) gives $h_J\ge(\dim U_J)\ln M(\alpha)$. Thus $s\gg D(m)$.

This proves the first bound in (1), which also implies the second if $t\le\ln(2N)$ since then $1/t\gg D(N)$ and $D(m)\gg D(N)$. We now assume

~~~math
                            L=t>\ln(2N)
~~~

and $L$ sufficiently large, handling bounded $N$ by the atom bound $1/2$ obtained by conditioning on all but one bit.

## One field for the starts and the step

Use the [hypersurface theorem (1)–(4)](a-hypersurface-of-controlled-measure-for-any-list-of-powers.md#a-model-that-preserves-the-relations) on $U_J$, with size bound $2N$ and $t+1$ generators given by the starts and $b$. All coefficient vectors have entries of size at most $m$ and (3) meets the height requirement. It gives a free abelian group $G$, a homomorphism $\ell:G\to\mathbb Z$, and labels

~~~math
                           g_i+jv,\quad 0\le j\lt m ,
~~~

where $\ell(g_i)$ is start $i$ and $\ell(v)=b$. The labels are distinct. In the fraction field of the resulting Laurent hypersurface, write $z_g=X^g$. Thus $z_g z_{g'}=z_{g+g'}$ and $z_g$ specializes to $\alpha^{\ell(g)}$ on the marked point. All rows of every $U_E$ vanish on the corresponding $z$ by (3). On **any** distinct labels in $G$, each rational space $V$ of identities on their monomials in this field satisfies

~~~math
                         h(V)\ge L^{-10}\dim V ,                      \tag{4}
~~~

where $h$ is log covolume of the saturated integer lattice. Indeed the log measure of the hypersurface is $\gg((t+1)^2\ln(4N))^{-3}\gg L^{-9}$.

We will also use the following slightly stronger numerical form of the same theorem. On at most $N$ distinct original integer positions generated, up to translation, by $k\le2N$ shifts with coefficients of magnitude $(2N)^{O(1)}$, every rational space of relations at $\alpha$ of height at most $N^{O(1)}$ satisfies

~~~math
                         h(V)\gg k^{-6}D(N)\dim V .                   \tag{5}
~~~

The implied constant depends just on the two fixed polynomial bounds. To see this, the [degree calculation at (8)](a-hypersurface-of-controlled-measure-for-any-list-of-powers.md) gives $`\ln(3D_*)\ll k\ln(4N\lambda)\ll k^2\ln(4N)`$ for the degree in the chosen variable. Here $\ln\lambda\ll k\ln(4N)$ was obtained there using the weaker measure estimate. Apply the full [one-variable estimate (1)](../2026-12-22/a-mahler-bound-in-one-variable-with-unrestricted-coefficients.md) at this degree. The lower bound on the log measure is $\gg k^{-6}D(N)$ by the same monotonicity as above. The height argument is unchanged.

## Counting sums of starts with the step available

Let $w\ge2$ be least with $w^3\ln w\ge\ln L$ and write $B=w^2\ln w\asymp F(L)$. At a given stage retain a nonempty set $I$ of starts, identified with their labels in $G$. Let $E$ be **all** $m|I|$ corresponding sites. Partition $I$ into nonempty groups $I_c$ with centers $c\in I_c$. Use a set $\mathcal S$ of at most $\sqrt L$ shifts in $G$ and define

~~~math
           V_h=\{jv: j\in\mathbb Z,\ |j|\le mh\}
                            +\Sigma_h(\mathcal S) ,
~~~

where $\Sigma_h$ allows sums of at most $h$ signed shifts with repetitions. Require $i-c\in V_{L^{10}}$ for each $i\in I_c$. Initially take all starts, singleton groups and no shifts.

Use the short basis of **the minimizer on $E$** as rows $u$ and form the matrix

~~~math
        C_{uc}=\sum_{i\in I_c}\sum_{j=0}^{m-1}u_{i,j}z_{i-c+jv},
             \qquad a=\dim\ker C
~~~

in the common field. Its kernel contains $(z_c)_c$, so $1\le a\le t$. Recomputing the minimizer allows short rows at every stage. Equation (3) keeps all identities valid in the original field.

We claim there are $V=V_h$ and $V'=V_{h'}$ with $h,h'\le L^{20}$ such that

~~~math
                   |wI+V|\le L^{20} a^w |V|,\qquad
                   |V'-V|\le2|V'| .                                 \tag{6}
~~~

Here $wI$ is the set of sums of exactly $w$ starts, with repetitions allowed. Set $H=L^{14}\ge w(t+1)(L^{10}+1)$. Find $h$ among the first $L$ positive multiples of $H$ with $|V_{h+H}|\le2|V_h|$, and $h'$ among the first $L$ positive multiples of $h$ with $|V_{h'+h}|\le2|V_{h'}|$. Both searches succeed since

~~~math
                 2mq+1\le |V_q|\le(2mq+1)(2q+1)^{\sqrt L}.
~~~

The lower bound uses $\ell(v)\ne0$. Thus $L$ successive doublings are impossible, as the factor $m$ cancels in comparing endpoints.

By Cramer's rule with a nonzero pivot minor $D_0$ of order at most $t$, each $D_0 z_i$ is a combination of $a$ free center monomials times monomials with offsets in $V_{(t+1)(L^{10}+1)}$. Use $D_0=1$ at rank zero. Each matrix entry has at most $N$ terms of size $O(N)$ before collecting monomials. Thus the integer coefficients in each expression have sum of absolute values at most $\exp(O(t\ln(2N)))$, counting all terms in all determinant expansions.

Choose one representation per $s_0\in wI+V$. Multiplication expresses $D_0^w z_{s_0}$ in products of $w$ free center monomials and one monomial in $V_{h+H}$. The integral coefficient matrix on these columns has rank $R\le 2|V| a^w$. The log of each column one-norm is $O(wt\ln(2N))=O(L^3)$. Also $\ln|wI+V|\le w\ln t+\ln |V|=O(L)$. On $R$ independent rows apply Hadamard to each maximal minor and count at most $|wI+V|^R$ minors. The kernel height, given by the primitive tuple of complementary minors, is at most $R L^5$ for large $L$. By $D_0\ne0$ in the field this kernel consists of identities on the monomials with labels $wI+V$. Hence (4) gives

~~~math
                    (|wI+V|-R)L^{-10}\le R L^5 ,
~~~

proving (6). We never divide at the marked point.

## Regrouping the starts

Apply the [conditioning argument (6)–(8)](a-nearly-linear-bound-in-the-rank-for-integer-relations-between-powers.md#grouping-with-a-growing-number-of-draws) to $I,V,V'$ with (6). We give the parameters to specify the effect of the interval in $V_h$. The information in a sum about one uniform start is bounded by $\ln t$, independently of the number of sites per start. Consequently that argument gives integers $l,r$ with $\ln(l+r)=O(B)$ and a law $\nu$ of a sum of $l$ uniform starts and $r$ uniform $V'$ draws. Put

~~~math
              f(y)=\sum_{g\in G}\sqrt{\nu(g)\nu(g-y)} .
~~~

For every $D\subseteq I$ of size at least $(1-1/w)|I|$, if $b_0$ is the largest number of $y\in D$ satisfying $f(i-y)\ge e^{-B}$ for a common $i\in D$, the cited conditional copy argument gives

~~~math
           \tfrac12 e^{-B/2}
              \le \frac{b_0^w |wI+V|}{|D|^w |V|}
              \le L^{20}(a b_0/|D|)^w .
~~~

Only $|V'-V|\le2|V'|$ is used to control the extra noise. In particular $\ln |V'|$ does not enter the information estimate. Since $\ln L/w\le B$, removing such neighborhoods until fewer than $(1-1/w)|I|$ starts remain gives new groups covering a set $I'$ with

~~~math
           |I'|\ge |I|/w,\qquad |I'_c|\ge \frac{|I|}a e^{-O(B)}.      \tag{7}
~~~

Use the [relative Fourier argument (9)](a-nearly-linear-bound-in-the-rank-for-integer-relations-between-powers.md#keeping-the-number-of-generators-small) with the symmetric set $V_{2rh'}$ in place of the old difference set. It contains $rV'-rV'$. In that argument the support of $\nu$ is covered by at most $t^l$ translates of $rV'$, so the same proof gives a set $\Delta$ of at most $4e^{2B}l\ln t$ generators. Every new difference from a center belongs to $\Sigma_{|\Delta|}(\Delta)+V_{2rh'}$.

For the next $\mathcal S$ take $\Delta$ and the multiples $2^j s$ of each old shift and of $mv$, for $0\le j\le\lfloor\log_2(2rh')\rfloor$. For the coefficient of $v$, divide its magnitude by $m$ and leave a signed remainder of magnitude less than $m$. Binary expansion represents the quotient and all coefficients of old shifts using at most $O(\ln L)(1+|\mathcal S|)$ terms. Thus the number of shifts and the word length apart from the remainder are bounded by

~~~math
                   \exp(O(B))+O(\ln L)(1+|\mathcal S|).
~~~

After at most $w$ rounds this is $\exp(O(B))$ since $w\ln\ln L=o(B)$. As $B=o(\ln L)$, the required number of shifts and radii hold throughout. At least $t/w^w=t\exp(-o(B))$ starts survive.

## Using every site of a free group

Let $a'$ be the new nullity on $I'$ using its own minimizer on the corresponding sites $E'$. Choose $a'$ free groups. Write $W$ for the rational annihilator of $U_{E'}$. After extending scalars to the common field, the projection of $W$ onto the union of the free groups contains the vector of monomials on each separate free group extended by zero on the others. Indeed prescribe one standard basis vector on the free center variables, solve the matrix equations, expand each center variable by its group column of offsets and multiply by the chosen center monomial.

The annihilator of this projection over $\mathbb Q$ consists of the rows of $U_{E'}$ supported on the free groups. Project it onto one group at a time and continue with the kernel. For the resulting rational spaces $R_c$ the dimension and [height inequalities for projection and kernel](sampling-additive-relations-between-labels.md#how-many-centers-remain-free) give

~~~math
             \sum_c(m|I'_c|-\dim R_c)\le d_{E'},\qquad
                           \sum_c h(R_c)\le h_{E'} .
~~~

Each $R_c$ consists of identities on its group by the separate columns just constructed. These are Laurent polynomial identities in the common field and thus vanish at the marked point. Applying $\ell$, the positions in each group are generated up to translation by $\exp(O(B))$ shifts, including $b$, with coefficients bounded by $m(L^{10}+1)$. By (5),

~~~math
                       h(R_c)\gg D(N)e^{-O(B)}\dim R_c .
~~~

Using (3) and (7) and $|I|\ge t/w^w$ gives

~~~math
        \frac{a'm|I|}{a}e^{-O(B)}
                \ll Ns D(N)^{-1}e^{O(B)},\qquad
        a'\le a\,s D(N)^{-1}e^{C_1 B}
~~~

for an absolute $C_1$. Starting with $a\le t$, if $s<D(N)e^{-(C_1+2)B}$, then after $w$ rounds the nullity is at most $te^{-2wB}<1$ since $wB\ge\ln t$. The center monomials always give a nonzero kernel vector. This proves (1).

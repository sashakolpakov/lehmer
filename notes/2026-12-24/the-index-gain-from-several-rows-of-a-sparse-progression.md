# The index gain from several rows of a sparse progression

## The row counts and the suborders

Use [retained indices and near-minimizers](long-progressions-in-many-directions-in-the-original-binary-sums.md#one-set-of-starting-points-for-every-step). Thus $n=2^j$, $p$ is an $n$-bit prime, $x$ has order at least $n$ modulo $p$ and

~~~math
 A=\sum_{i=0}^{n-1}\{0,x^i\},\qquad S=\ln|A|,\qquad s=S/n .
~~~

The minimum $`s_j`$ of $s$ satisfies $`i^3s_i\ge j^3s_j`$ for $`j<i\le2j`$, $`s_j\to0`$ and $`s\le(1+O(1/j))s_j`$. Take the [retained lift](../2026-12-23/an-upper-bound-on-doubling-at-the-retained-lengths.md#paying-for-the-initial-lift) $\alpha$ of degree $d$, log Mahler measure $H$, minimal polynomial $P$ and order $O=\mathbb Z[\alpha]$. Write

~~~math
    X=S-nH,\qquad L=\ln(1/H),\qquad W=XH^{1/3}/L .
~~~

We have $H\sim s$, $X\ll S/j$, $d\ll W=o(X)$ and $d\ln n=o(S)$. Every nontorsion unit of degree at most $n$ has log measure at least $(1-o(1))H$. All binary partitions here agree at $\alpha$ and $x$ by the norm test $`nH+d\ln n<\ln p`$.

Take an integer stride $t\ge2$ with $\mathbb Q(\alpha^t)=\mathbb Q(\alpha)$. Write $\beta=\alpha^t$, $`O_t=\mathbb Z[\beta]`$ and $`I_t=[O:O_t]`$. For a nonempty set of rows $`E\subseteq\{0,\ldots,t-1\}`$ put

~~~math
    A(E)=\sum_{\substack{0\le a\lt n\\a\bmod t\in E}}\{0,x^a\},\qquad
    S(E)=\ln|A(E)|,\qquad
    L_E=\sum_{i\in E}\alpha^i O_t .
~~~

**Theorem.** There is an absolute $c>0$ such that for every such stride with

~~~math
                     t\le c\min(1/H,S/X)                             \tag{1}
~~~

and every $\varnothing\ne F\subseteq E$,

~~~math
 \boxed{\displaystyle
           S(E)-S(F)\ge\ln[L_E:L_F]-o(X).}                          \tag{2}
~~~

The error is uniform and is paid once regardless of the number of rows. It suffices to keep the first $`\lceil C_1 X/H\rceil`$ positions of each added row, for an absolute constant $`C_1`$. In particular, adding this much of row $i$ to row zero gives at least $`\ln[O_t+\alpha^iO_t:O_t]-o(X)`$ additional nats. The upper cutoff in (1) tends to infinity at every slow retained rate.

There is a stronger statement about the residues themselves. Use the algebraic readings of the added rows. In $`L_E/L_F`$ they contain a translate of a subgroup of index $\exp(o(X))$. The same algebraic integer $`z_t\in O_t`$ works for all $E,F$ at that stride. The subgroup is the image of $`z_t L_E`$, and

~~~math
              0\le\ln|N_{\mathbb Q(\alpha)/\mathbb Q}(z_t)|=o(X).
~~~

There is also a volume bound retaining the dilation factor. Write $`S_i=S(\{i\})`$. For the full set of rows,

~~~math
 \boxed{\displaystyle
      S\ge\frac1t\sum_{i=0}^{t-1} S_i+\ln I_t+d\ln t-O(W),
                \qquad X\ge\ln I_t+d\ln t-O(W).}                    \tag{3}
~~~

The first inequality only needs $td\le n$ and degree preservation. The second uses $tH$ sufficiently small. This complements the [full-index inequality (1)](../2026-12-23/the-full-index-in-ordinary-sums-at-every-power-of-small-measure.md#the-comparison), which has finer errors under a rate and width restriction. The new part of (2) concerns the gain on a specified subfamily of rows.

## A direct volume comparison

Let $K$ be the image of $[-1/2,1/2]^n$ under the power columns in the basis of $O$. The [identity-image estimate (3)](the-affine-minimum-at-logarithmic-precision.md#the-uniform-estimate) gives $\ln\mathop{\mathrm{vol}}K=S+O(W)$. Write $`K=\sum_i K_i`$ according to the $t$ rows. If $td\le n$, every row contains the image of a fundamental cell of $`\alpha^i O_t`$ as its first $d$ segments. That lattice has index $`I_t`$ in $O$ since $\alpha$ is a unit. Attach its half-open cell to each distinct reading in the row. These disjoint cells lie in a translate of $`2K_i`$, so

~~~math
                      \ln\mathop{\mathrm{vol}}K_i\ge S_i+\ln I_t-d\ln2.
~~~

Apply Brunn–Minkowski followed by the arithmetic-geometric mean inequality to the volume radii of the $`K_i`$. This proves the first bound in (3). With $`m_i`$ sites on row $i$, we have $`S_i\ge m_i tH`$ when $tH$ is sufficiently small. Indeed either the row rate exceeds a small absolute constant or the [native support bound (3)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept) applies to $\beta$. Its minimizing gcd contains the minimal polynomial of $\beta$, which has log measure $tH$. Summing proves the second bound. In (1), $td\le n$ eventually and $`\ln I_t\le2X`$.

## A multiple for the powered unit

Write $B$ for the minimal polynomial of $\beta$, $b=tH$ and $m=\lfloor n/t\rfloor$. For a polynomial $D$ write $`H_D=\ln M(D)`$ and $`E_D(v)`$ for the log covolume of its first $v$ coefficient shifts minus $`vH_D`$. We set $`E_1=0`$. The excess is nonnegative, nondecreasing and concave by Jensen and orthogonalization. The retained lift has $`E_P(n)\ll X`$.

Fix $`0<\lambda\le10^{-6}`$. Take $`M=\lceil C_0 X/H\rceil`$ with a sufficiently large absolute $`C_0`$, and then take $c$ in (1) sufficiently small. We can require $b\le\lambda/10$ and $2M/m$ below any prescribed fixed positive threshold. In particular $4tM\le n$. The [powered-layer inequality (8)](../2026-12-18/interleaving-the-local-depths-at-a-powered-multiplier.md#distributing-the-excess-over-all-powered-polynomials) at width $4M$ on each row gives

~~~math
                 E_B(2M)\le E_P(4tM)+db\ll X .                       \tag{4}
~~~

The implicit constant here is independent of $`C_0,c`$.

Use the [stable pair construction](../2026-12-23/a-stable-recurrence-with-few-extra-roots.md#finding-a-stable-pair-of-widths) on $[M,2M]$ at price $\lambda$. At width $M$ the greatest-rank minimizing sublattice of the fitting multiples of $B$ has codimension at most $`d+(Mb+O(X))/\lambda<M/2`$ by comparison with the full lattice. Thus adjacent equal codimensions occur at some $w,w+1$ in the interval. At $w$ the minimizing lattice consists of all fitting multiples of $G=BC$ with $C$ primitive integral. Put $a=\deg C$ and $g=w-d-a$. Optimality gives

~~~math
       E_G(g)+(\lambda-b)a+gH_C\le E_B(w-d)\ll X .                   \tag{5}
~~~

In particular $a=O(X)$, $g\sim w$ and $`H_C\ll H/C_0`$. Both ends of $C$ have modulus one for large inputs. By choosing $`C_0`$ sufficiently large, $`H_C<H/2`$. The degree-$`n`$ lower bound forces $C$ to be cyclotomic, allowing products, repetitions and $C=1$. Take $C$ monic.

We need two small errors,

~~~math
            E_C(g)=o(X),\qquad \ln|\mathop{\mathrm{Res}}(B,C)|=o(X).     \tag{6}
~~~

We prove them next. The issue here is that $b$ itself can stay positive.

## Averaging with reciprocal prime weights

Assume $a>0$. By [cyclotomic removal (1)](../2026-12-18/removing-all-cyclotomic-factors-from-a-small-shift-volume.md#the-polynomial-comparison), (5) and the [disjoint power bases](../2026-12-21/a-shorter-width-for-comparison-with-the-full-zonotope.md#the-cost-of-the-cyclotomic-part),

~~~math
         a\ln(g/a)\ll Y:=E_C(g)\ll X,\qquad a\ll X/L ,
~~~

since $g\asymp X/H$ and initially $a=O(X)$. Set $l=\lfloor g\sqrt H\rfloor$ and $v=g-l$. Then $\ln(l/a)\ge\tfrac13\ln(g/a)$ eventually.

Use the [circle estimates (4), (6)–(8)](../2026-12-23/joint-readings-and-fixed-powers-at-the-leading-rate.md#covolumes-and-circle-densities). Denote the folded root measure of $D$ by $`\mu_D`$, and use the pairing $\mathcal B$ with kernel $`-\ln|2\sin\pi x|`$ on the circle, with squared seminorm $`\|\cdot\|^2`$. At width $v$ its optimizing density $`\nu_D`$ has mass $`d_D=\deg D`$, cap $`v+d_D`$ and satisfies

~~~math
 \begin{aligned}
  E_D(v)&\le \mathcal L_D(v)
       =\mathcal B(\mu_D,\nu_D)-\tfrac12\|\nu_D\|^2
       = v\delta_D+\tfrac12\|\nu_D\|^2\le E_D(v)+d_D/2,
  \\ \mathcal B(\mu_D-\nu_D,\xi)&\ge-\delta_D\int\xi
                          \qquad(\xi\ge0),\qquad \delta_D\ge0.
 \end{aligned}
~~~

Here $`\mathcal L_D`$ maximizes the displayed functional over the mass and cap constraints. For coprime monic unit polynomials $D,F$ the resultant inequality is

~~~math
 \mathcal B(\mu_D,\mu_F)
       \le d_F H_D+d_D H_F-\ln|\mathop{\mathrm{Res}}(D,F)|.
~~~

In particular $`\nu=\nu_B`$ has $`\|\nu\|^2\ll X`$ and $`\delta_B\ll H`$ by (4).

For each prime $3\le q\le\sqrt L$ let $`\rho_q`$ be the pushforward of $\nu$ under multiplication by $q$ on the circle. Fourier expansion gives $`\|\rho_q\|^2\le q\|\nu\|^2`$. For different primes $q,r$ the two powered lists of roots are disjoint since their absolute logarithmic heights are different. Take all roots with multiplicities. The sine product pushes the potential inequality forward with error $`q\delta_B`$ at $q$. Applying the two potential inequalities and then the resultant bound yields

~~~math
              \mathcal B(\rho_q,\rho_r)
                   \le d(q+r)(b+\delta_B)=o(X) .
~~~

This is uniform since $d\ll W$. Let $`Z=\sum_q 1/q`$ and $`\rho=Z^{-1}\sum_q\rho_q/q`$. Then

~~~math
              \|\rho\|^2\ll X/Z+o(X)=o(X) .                          \tag{7}
~~~

The diagonal terms cost $O(X/Z)$ and $Z\to\infty$ by divergence of the reciprocal prime sum. There is no need to exclude primes where powering $\beta$ lowers its degree.

For completeness write $`C=\prod_j\Phi_j^{a_j}`$ and $`C'_q=\prod_j\Phi_j^{a_{qj}}`$. The [cyclotomic correction (8)](../2026-12-21/a-shorter-width-for-comparison-with-the-full-zonotope.md#the-prime-strides) gives

~~~math
    C(T)\mid C(T^q)C'_q(T^q),\qquad
    \deg C'_q\le a/(q-1),\qquad \mathcal L_{C'_q}(v)\ll X/q .
~~~

Indeed the second through penultimate powered layers are $`C'_q`$. At row width $2v$ their total excess is bounded by $`E_C(2qv)\ll Y`$ by the [angular width comparison (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error), since $\ln(g/a)\gg L$. This also handles the degree error in the density comparison.

The cyclotomic quotient in the divisibility has degree $O(qa)$, so its pairing with $\nu$ is at most $`O(qa(b+\delta_B))=o(X)`$ by the resultant and potential inequalities. Use the sine product on the two composed polynomials. Then

~~~math
 \begin{aligned}
      \mathcal B(\nu,\mu_C)&\ge
            \mathcal B(\rho_q,\mu_C)+\mathcal B(\rho_q,\mu_{C'_q})-o(X)
       \\ &\ge \mathcal B(\rho_q,\nu_C)-O(X/\sqrt q)-o(X).
 \end{aligned}
~~~

The replacement of each second argument by its optimizer at $v$ costs $O(dX/v)=o(X)$ and Cauchy–Schwarz gives the correction bound. Average with weights $1/(qZ)$. The correction averages to $O(X/Z)$ and (7) bounds the main pairing below by $-o(X)$. Thus $`\mathcal B(\nu,\mu_C)\ge-o(X)`$, which by the resultant inequality proves the second assertion of (6).

To see the first, test $`\mathcal L_G(g)`$ with the sum of $\nu$ and the optimizer for $C$ at width $l$. The masses and caps add exactly. In the mixed term the remaining pairing costs at most $`a\delta_B`$ on the lower side. With the degree errors $o(X)$ this gives

~~~math
                 E_G(g)\ge E_B(v)+E_C(l)-o(X).
~~~

But $`E_B(w-d)-E_B(v)\ll X(a+l)/v=o(X)`$ by concavity. Hence $`E_C(l)=o(X)`$ by (5). The same angular width comparison from $l$ to $g$ gives $Y=o(X)$, proving (6).

## One binary translate for every ideal

Put $`z_t=C(\beta)`$, which is nonzero with the norm stated above by (6). Let $h$ be any width with $`C_1 X/H\le h\le m`$, where $`C_1`$ is sufficiently large compared to $`C_0`$. This range is nonempty by choosing $c$ in (1) sufficiently small. Write $`\mathcal A_h=\sum_{j=0}^{h-1}\{0,\beta^j\}`$ in $`O_t`$. There is one $`y\in O_t`$ such that for **every** ideal $`J\subset O_t`$ with $`\ln[O_t:J]\le hb/2`$,

~~~math
                 y+z_t O_t\ \subseteq\ \mathcal A_h+z_t J .          \tag{8}
~~~

Use power coordinates in $`\mathcal O_G=\mathbb Z[T]/(G)`$ and let $`V_G`$ denote its first $h$ power columns. At the width $w$ above the [dual and endpoint estimates](../2026-12-23/a-stable-recurrence-with-few-extra-roots.md#the-dual-and-the-endpoint-projections) follow from optimality at price $\lambda$. Every rank-$`r`$ dual sublattice of the fitting shifts of $G$ has determinant at least $e^{-r\lambda}$ and each subsequent log covolume increment is at most $\lambda$. Since $w/h\le2M/h$ is sufficiently small, the [oblique covering estimate and integer center](../2026-12-23/an-oblique-cube-on-the-rank-increases-of-a-relation-lattice.md#an-integer-center-and-the-passage-to-bits) give a fixed integer vector $`y_G`$ with

~~~math
        (y_G+V_G[-0.01,0.01]^h)\cap\mathcal O_G
                              \subseteq V_G\{0,1\}^h .                \tag{9}
~~~

Take $`y=y_G\bmod B`$. We apply the argument of the [quotient lemma (5)](common-choices-before-selecting-the-powers.md#a-quotient-of-two-recurrence-lattices) with a finite-index restriction. For $h-d\le i\le h$ write $`\mathcal T_D(i)`$ for the integral multiples of $D$ fitting on $i$ sites. Use the lattice

~~~math
         \Lambda_i=
         \{C f\in\mathcal T_C(i): f(\beta)\in J\}/\mathcal T_G(i)
~~~

with the metric of orthogonal projection off the denominator. It identifies with $J$ by division by $C$ followed by evaluation at $\beta$, since $i\ge d+a$. Its dual has log covolume

~~~math
         \ln\det\mathcal T_G(i)-\ln\det\mathcal T_C(i)
                              -\ln[O_t:J]\ \ge\ hb/3
~~~

eventually. Indeed the numerator has index $`[O_t:J]`$ in $`\mathcal T_C(i)`$. The first log determinant is at least $(i-d-a)b$, while the second is at most $`(1+i/g)E_C(g)=o(iH)`$ by subadditivity and (6).

We spell out the restriction step. The two coefficient paddings induce contractions $`\Lambda_i\to\Lambda_{i+1}`$, isomorphisms of integral groups corresponding to the identity and multiplication by the unit $\beta$. On the dual lattices take a greatest-rank minimizer of $\ln\det U-(\mathop{\mathrm{rank}}U)\ln R$ with $R=\exp(hb/(4d))$. By the contraction argument of the quotient lemma both dual restrictions send the longer optimizer into the shorter one. Indeed a quotient of the longer optimizer has covolume at most $R$ to the power of its rank by minimality against its kernel. Map into the shorter lattice and project off the shorter optimizer. The determinant can only decrease, so adjoining the image cannot increase the objective.

If the minimum at $h$ were negative, the minima at all these widths would be negative and two adjacent positive ranks would agree. The shorter rational span there would be invariant by the transpose of multiplication by $\beta$, hence full by irreducibility. Its objective is positive by the displayed determinant bound. This contradiction proves every rank-$`r`$ sublattice of $`\Lambda_h^\vee`$ has determinant at least $R^r$.

By the [central section covering estimate](../2026-12-23/the-doubling-cost-at-all-later-widths-and-alphabets.md#filling-the-inner-digit-box-for-five-or-more-copies), $`\Lambda_h`$ has covering radius at most $\pi/R=o(1)$ in the ambient coefficient sup norm on its projected span, since $hb\gg X\gg d L/H^{1/3}$. Given $`a_0\in O_t`$, take an integral representative $C f$ with $`f(\beta)=a_0`$ and project off $`\mathcal T_G(h)`$. Subtract a lattice point of $`\Lambda_h`$ within this radius. The difference is a real vector in $[-0.01,0.01]^h$ whose reading modulo $G$ is integral, because projection only removed a real multiple of $G$. Modulo $B$ its value lies in $`z_t a_0+z_t J`$. Apply (9) to this point plus $`y_G`$ and reduce modulo $B$. This proves (8).

## Adding all the requested rows

For $i\in E\setminus F$ use the ideal

~~~math
              J_i=\{a\in O_t:\alpha^i a\in L_F\}.
~~~

It is an ideal because $`L_F`$ is an $`O_t`$-module. Its index is at most $`[O:L_F]\le I_t`$ by the additive map $`a\mapsto\alpha^i a\bmod L_F`$, since $F$ contains at least one row. Thus (8) applies already at $`h=\lceil C_1 X/H\rceil`$ by (3), since $`hb/2\ge C_1 X`$ and $`\ln I_t\le2X`$. Each row has at least $m\ge h$ positions. Modulo $`L_F`$ the sum of the shortened rows therefore contains

~~~math
                 \sum_{i\in E\setminus F}\alpha^i y + z_t L_E
                                            \pmod {L_F}.
~~~

The subgroup has index at most $`[L_E:z_t L_E]=|N_{\mathbb Q(\alpha)/\mathbb Q}(z_t)|`$. This explains why the error is independent of the number of added rows. Choose a representative for each reached class and add to it all readings on $F$. The resulting sets are disjoint in $O$. The full-word norm test transfers their cardinality to the prime group, proving (2).

For example, along strides in (1) with $tH$ bounded below by a positive constant, two rows use only $O(S)$ sites. The log count of the first row is at least $\lfloor n/t\rfloor tH\sim S$. The second row recovers the indicated subgroup index to within $o(X)$ in logarithms. The existence of such strides is not assumed in (2).

## When there is an initial power substitution

For completeness one can always use (2) at prime strides in (1) after grouping positions. Write $`P(T)=P_0(T^u)`$ with $u$ maximal and put $\theta=\alpha^u$. For every prime $t$, raising $\theta$ to $t$ preserves degree by the [retained height comparison and relative norm argument](../2026-12-23/an-upper-bound-on-doubling-at-the-retained-lengths.md#choosing-the-multiple-at-a-width-controlled-by-the-excess). Group the original positions as $u j+i$ for $`0\le i<u`$. A row now consists of the positions with fixed $j\bmod t$, using all $i$ that fit. Use $`L_E^{(0)}=\sum_{a\in E}\theta^a\mathbb Z[\theta^t]`$.

Then the gain from rows $F$ to rows $E$ is at least

~~~math
                        u\ln[L_E^{(0)}:L_F^{(0)}]-o(X).
~~~

Indeed the $u$ separate coordinates are independent algebraically since $1,\ldots,\alpha^{u-1}$ are a basis over $\mathbb Q(\theta)$. Use $`X_0=X/u`$, $`d_0=d/u`$ and $`n_0=\lfloor n/u\rfloor`$. Orthogonal splitting of the shifts gives $`E_{P_0}(n_0)\ll X_0`$, and $`d_0\ll X_0H^{1/3}/L`$. The proof of (4)–(9) only needs these bounds, $tH\le c$, the degree-$`n`$ height comparison and $`4tM\le n_0`$ with $`2tM/n_0`$ sufficiently small at $`M=\lceil C_0 X_0/H\rceil`$. These hold by (1), decreasing $c$ if necessary.

To check the index bound used after (9), split the original zonotope into these $t$ grouped rows. Each contains a basis cell of the direct sum of $u$ copies of the corresponding one-row lattice, whose index in $O$ is $[\mathbb Z[\theta]:\mathbb Z[\theta^t]]^u$. Apply the proof of (3) directly, adding the native count over all $u$ coordinates. This gives $`\ln[\mathbb Z[\theta]:\mathbb Z[\theta^t]]\le 2X_0`$. Now use (8) separately in each coordinate at width $`\lceil C_1 X_0/H\rceil`$. The subgroup index errors add in logarithms to $`u\,o(X_0)=o(X)`$, as claimed.

## A sparse mask also controlling the largest atom

There is a different sparse choice which always attains the information bound to first order, including for fair bits. At every retained input above there is a set $I\subseteq[0,n)$ with

~~~math
 \begin{aligned}
            |I|&\sim S/\ln2,
   \\ -\ln\max_y\Pr\left(\sum_{i\in D}\xi_i x^i=y\right)
                 &\ge |D|\ln2-o(S)\qquad(D\subseteq I),
 \end{aligned}                                                       \tag{10}
~~~

where the $`\xi_i`$ are independent fair bits. The error is uniform over subsets. Moreover $I$ can repeat the same pattern inside a growing number of separated intervals, with exact injectivity between the **distinct totals** of those intervals. Within each interval the pattern is a union of disjoint consecutive runs of a common length tending to infinity. No injectivity between runs within one interval is claimed.

Choose $r\to\infty$ sufficiently slowly that $rd\ln n=o(S)$. Put $h=\lceil 2d\ln n/H\rceil$ and $v=\lfloor(n-(r-1)h)/r\rfloor$. Use $r$ intervals of length $v$ with gaps $h$. Their distinct full binary totals give distinct sums. In fact a collision at the first differing interval gives a nonzero $z$ for which $z,\alpha^{n+h}z$ both have signed readings on $n$ positions, by the padding argument of [the separated-block estimate (7)](ordinary-binary-words-on-many-separated-blocks.md#a-finite-estimate-for-the-largest-fiber) and exact lifting. At conjugates of modulus at most one the first reading bounds $`|z|`$ by $n$. At each conjugate $\gamma$ outside the circle the second bounds the corresponding modulus by $`n|\gamma|^{-h}`$. The absolute norm is then at most $`n^d e^{-hH}<1`$, impossible.

Now $v\sim n/r$, $M'=vH\sim S/r$ and $d\ln(6v)=o(M')$. At the algebraic unit apply the [sampled-cluster theorem (1)](../2026-12-21/low-weight-relations-in-clusters-of-random-positions.md#sampling-a-cluster-at-each-start) at stride one with any fixed cluster length $a$. Choose $k=\lceil M'/(a\ln2)\rceil$ starts uniformly without replacement from $[0,v)$. On all $ak$ slots one has, with probability tending to one, minus log largest atom at least the number of fair slots times $\ln2$ less $o(M')$, simultaneously after making any other slots deterministic. Indeed the theorem charges a fair slot at least $\min(\ln2,M'/(ka))=\ln2-o(1)$.

Discard clusters meeting another or extending beyond the interval. The expected fraction discarded is $O(ak/v+a/v)=o(1)$. Hence one realization has the stated atom bound and retains $(1-o(1))k$ clusters. We may also discard starts at distance exactly $a$ from another start at the same cost. Let $a$ tend to infinity sufficiently slowly by a diagonal choice. Repeat the retained pattern on every interval. Independence of the bits and injectivity between interval totals make the largest probabilities multiply for every choice of the subset. This proves (10), since $rM'\sim S$. In particular at $D=I$ the sparse word has both log support and minus log largest probability asymptotic to $S$.

Neither (2) nor (10) provides a uniform positive lower bound on $S/n$.

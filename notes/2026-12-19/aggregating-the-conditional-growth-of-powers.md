# Aggregating the conditional growth of powers

For a list of $m$ primes in one dyadic interval we get an extra contribution of order $m$ times the ordinary two-block loss. This is on top of the entire measure term. After revealing the ordinary reading, every prime in the interval except a bounded number still contributes at least a fixed positive fraction of the loss beyond its measure term.

## Statement in one prime cycle

Use the [conditional growth experiment](conditional-growth-by-multiplying-the-exponent-list.md#a-finite-inequality) in width $n=2^j$. Write $x$ for any minimizing multiplier, $S=\ln Y_n(x)$ for the minimum log support, $s=S/n$, and put

~~~math
        Q=2S-\ln Y_{2n}(x),\qquad M=S-Q .
~~~

For a finite list $A$ of distinct positive integers, use the same bits in every reading and put

~~~math
  V(A)=\ln\#\{(W(x^i))_{i\in A}:W\text{ a binary polynomial of width }n\},
     \qquad Y(A)=V(A)-M\sum_{i\in A}i .
~~~

In particular $`Y(\{1\})=Q`$. Use zero for the empty set. Assume $s_j\to0$ and use exactly the small-loss indices and exceptional set of [the conditional growth theorem (1)](conditional-growth-by-multiplying-the-exponent-list.md#a-finite-inequality). Thus $b=Q/(2S)\to0$, and the removed small-loss indices through $N$ have total $b_j$ of order $o(\ln(1/s_N))$.

**Theorem.** There are absolute constants $c>0$ and $C$ such that for every fixed finite set $\mathcal P$ of primes greater than three, the following hold at every sufficiently late retained index. For example take all primes of any fixed interval $[u,2u]$, $u\ge5$.

* For every subset $A\subseteq\mathcal P$ with $|A|\ge3$,

~~~math
                         \boxed{Y(A)\ge c |A| Q.}                      \tag{1}
~~~

* Given any $`J\subseteq\{1\}\cup\mathcal P`$, at most $C(1+|J|)$ primes $p\in\mathcal P\setminus J$ fail

~~~math
        \boxed{V(J\cup\{p\})-V(J)\ge pM+cQ.}                           \tag{2}
~~~

* For every $p\in\mathcal P\setminus J$, including the possible exceptions in (2), the same difference is at least $pM-o(Q)$.

The late-index threshold and the rate of the little-oh can depend on $\mathcal P$. The constants in (1) and (2) do not. In particular one may take $`J=\{1\}`$ and the bound on the number of exceptions stays fixed as the prime interval grows. The previous conditional inequality gave $pM-o(Q)$ for this case, and an extra $Q-o(Q)$ over the measure term for a whole list starting with one.

## Remainders and stability under fixed changes of width

Use the nontorsion polynomial $P$ of the minimizing lift at threshold $\ln\sqrt2$, with multiplicities. Let $H=\ln M(P)$, where $M(P)$ denotes Mahler measure, $D=\deg P$, and $X=S-nH$. By [the common polynomial comparison (5)](the-loss-at-many-strides-of-the-same-minimizing-word.md#a-polynomial-valid-over-the-whole-range-of-widths) and [the two-block estimates (3)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept),

~~~math
                  X=(1+o(1))Q=o(S),\qquad D=o(X).
~~~

For now allow any fixed finite set $A$ of products of primes in $\mathcal P$, including one. Write $G_i$ for the monic polynomial on the $i$-th powers of the roots of $P$, retaining multiplicities. The [fixed-exponent injectivity theorem](the-size-of-a-power-fiber-at-arbitrary-exponents.md#excluding-first-collisions-at-every-fixed-exponent-with-least-prime-at-least-five) and the [comparison at distinct powers (13)–(14)](one-representative-per-power-fiber-at-a-binary-minimum.md#comparing-two-powers) give injective power maps on the roots, pairwise coprimality at distinct indices and

~~~math
     d_{G_i}=D,\qquad h_{G_i}=iH,\qquad E_{G_i}(n)\ll X .
~~~

Here $d_R$ denotes degree, $h_R$ log measure and $E_R(v)$ log shift volume minus $v h_R$. The implied constant is absolute even though the starting index depends on the exponents. Set $P_A=\prod_{i\in A}G_i$, $h_A=h_{P_A}$. Use $L_v(A)$ for the log number of binary remainders modulo $P_A$ at width $v$. By the [one-width transfer from remainders](conditional-growth-by-multiplying-the-exponent-list.md#from-the-remainders-to-the-maximizing-fiber),

~~~math
                  V(A)=L_n(A)+o(X) .
~~~

Indeed each component costs at most $\exp(o(X))$ remainders per native reading by applying the stated transfer to that exponent. The fixed list gives the same error on a log scale. Conversely each joint remainder determines all the actual readings. In particular

~~~math
                    Y(A)=L_n(A)-nh_A+o(X).                            \tag{3}
~~~

We need the following estimate also when widths increase during the counting argument. For every fixed $0\lt c_1\lt1$,

~~~math
       L_v(A)-v h_A=L_n(A)-nh_A+o(X)
                       \qquad (c_1 n\le v\le n).                     \tag{4}
~~~

First $E_{P_A}(n)\ll_A X$ by the [common-width resultant inequality (3)](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md#sorting-the-rotations) applied to the coprime factors at width $2n$. The terminal correction is at most $d_{P_A}h_A=o(X)$ and subadditivity bounds each input excess by $2E_{G_i}(n)$. The [recurrence upper bound (8)](the-joint-cost-of-power-readings-after-keeping-every-shorter-tail.md#an-upper-bound-from-the-recurrence-space), applied separately to each $G_i$, gives

~~~math
                      L_v(A)\le v h_A+C |A|X                         \tag{5}
~~~

with absolute $C$ for $c_1 n\le v\le n$.

Assume $A$ nonempty. Let $F$ be the actual gcd at threshold $\ln\sqrt2$ for the reading **modulo $P_A$** at width $v$. We use the [joint version of the two-block estimates](the-joint-deficit-over-an-expanding-window-of-earlier-minima-and-strides.md#the-projected-volume-for-the-pair). The relation lattice consists of all fitting multiples of $P_A$, the additive group is torsion-free and the shift invertible. These properties also hold with repeated roots. The rate tends to zero by (5). Therefore $P_A\mid F$ and, putting $X_F=L_v(A)-v h_F$,

~~~math
        0\le X_F\le C |A| X,\qquad
                  d_F+E_F(v)\ll X_F .
~~~

In fact $F/P_A$ is cyclotomic, allowing an empty product. Its measure satisfies $v h_{F/P_A}\le C|A|X$ and the [quotient estimate (7)](the-nontorsion-factors-at-a-minimum-and-their-overlap-at-every-short-power.md#estimates-for-taking-a-quotient) gives degree plus shift excess $O_{A,c_1}(X)$ at width $n$, using subadditivity over a bounded number of blocks. A nontorsion root would therefore give $S\ll_{A,c_1} X$ by the minimality comparison (6) there, which contradicts $X=o(S)$.

Hence $h_F=h_A$. Apply the [later-width upper bound (24)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#retaining-the-full-support-excess-at-every-later-width) from $v$ to $n$, giving $L_n(A)-nh_A\le X_F+o(X)$. Its proof after the projected volume formula uses only the fixed polynomial, padding the relation lattices and the quotient volumes, all valid here. For the reverse inequality use [earlier support (3)](conditional-growth-by-multiplying-the-exponent-list.md#multiplying-all-the-exponents-by-the-same-integer), whose degree error is $O_A(D)=o(X)$. This proves (4).

## Adding primes in any order

Let $p\in\mathcal P$ be absent from the prime factors of every element of $J$. Write $\Delta$ for the log of the largest number of $G_p$ remainders in one fiber of the $J$ remainders at width $n$. We claim

~~~math
                    \Delta\ge npH-o(X).                               \tag{6}
~~~

Use the box $\mathcal R$ of all products with exponents from $0$ to $K-1$ on $\mathcal P$, and put $B=(J\mathcal R)\setminus(p\mathcal R)$, $R=|\mathcal R|$. Thus $|B|\ll_{J,p}R/K$. Order the $r_a$ in $\mathcal R$ by **increasing valuation at $p$**, with ties arbitrary. Put $`A_a=B\cup\{pr_1,\ldots,pr_a\}`$, $A_0=B$ and $m_a=\lceil n/r_a\rceil$. Then $Jr_a\subseteq A_{a-1}$ because $ir_a=pr_b$ with $i\in J$ forces the valuation of $r_b$ to be one less than that of $r_a$.

Send a word $W$ of width $m_a$ to $W(T^{r_a})$ at width $n$. By the [power divisibility identity](conditional-growth-by-multiplying-the-exponent-list.md#multiplying-all-the-exponents-by-the-same-integer) this gives

~~~math
          L_{m_a}(A_a)-L_{m_a}(A_{a-1})\le\Delta .
~~~

For each fixed $K$, apply (4) on both sides of the difference. At width $n$ the excesses over the corresponding linear terms telescope when summed over $a$. The last excess is nonnegative by the actual gcd bound and the first is at most $C|B|X$ by (5). Since $m_a pr_a\ge np$,

~~~math
               R\Delta\ge RnpH-C|B|X-o_K(X).
~~~

First let $j$ increase, then take $K$ arbitrarily large. This proves (6).

We will also use the reverse bound for an arbitrary new exponent $p$, with no coprimality assumption on the indices beyond distinctness and the choice from our fixed products. At width $n$ let $U$ be the set of joint remainders for $`J\cup\{p\}`$. Then $\ln|U+U|\le\ln|U|+o(X)$ by the [sumset argument (5)](conditional-growth-by-multiplying-the-exponent-list.md#from-one-fiber-to-the-total-count) applied directly to these remainders. Its error is $o(X)$ since the actual excess there is $O_{J,p}(X)$ as above. Translating a largest fiber by one representative of every $J$ reading gives disjoint translates in $U+U$. Thus

~~~math
              \Delta\le L_n(J\cup\{p\})-L_n(J)+o(X).
~~~

By (3) and (6), adjoining a prime absent from the other factorizations gives

~~~math
                     Y(J\cup\{p\})\ge Y(J)-o(X).                       \tag{7}
~~~

For later use, the same upper bound for $\Delta$ implies for any disjoint fixed lists $J,B$,

~~~math
    Y(J\cup B)-Y(J)
       \le\sum_{p\in B}\big(Y(J\cup\{p\})-Y(J)\big)+o(X).              \tag{8}
~~~

Indeed in a $J$-fiber the number of joint $B$ remainders is bounded by the product of the corresponding maximum counts. Subtract the linear terms and apply (3).

## A determinant inequality for coprime exponents

Write $e_i=E_{G_i}(n)$, so $e_1=E_P(n)\gg X$ by the recurrence upper bound at the root of $P$ giving the minimum, since $D=o(X)$. For relatively prime fixed products $u,v>1$ of primes in $\mathcal P$ we claim

~~~math
               \boxed{e_1+e_{uv}\le e_u+e_v+o(X).}                   \tag{9}
~~~

We give the details of the quadratic calculation. On the unit circle in turns let $V_0(t)=-\ln|1-e^{2\pi i t}|$. To each polynomial attach the measure $\mu$ formed by the Poisson probabilities at the root angles with radii $\exp(-|\ln|z||)$, using point masses at radius one and including multiplicities. For a real density set $`\|f\|_*^2=\sum_{l\ge1}|\widehat f(l)|^2/l`$ and use the real pairing.

Use the [variational formula (2)](../2026-12-18/removing-all-cyclotomic-factors-from-a-small-shift-volume.md#testing-a-quotient-of-coprime-polynomials) at width $n$ for $P$. There is a maximizing density $\nu$ of mass $D$, between zero and $n+D$, with

~~~math
         V_0*(\mu_P-\nu)=h-\bar h,\quad h\ge0,\quad
                     \bar h=\int h,\qquad n\bar h=o(X).              \tag{10}
~~~

The last assertion follows from the [logarithmic gain (6)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#an-energy-gain-from-the-saturated-intervals), since $E_P(n)=O(X)$ and $n/D\to\infty$. It passes to roots on the circle by the same weak limit as the variational formula.

For positive integer $i$ let $U_i$ push densities forward by the map $t\mapsto it$, so $\widehat{U_i\nu}(l)=\widehat\nu(il)$. Injectivity on the roots gives $\mu_{G_i}=U_i\mu_P$, and the Fourier coefficients of $V_0$ give

~~~math
          V_0*(\mu_{G_i}-U_i\nu)=i(U_i h-\bar h).
~~~

For any fixed list $A$ of our products this proves

~~~math
        E_{P_A}(n)=\frac12\left\|\sum_{i\in A}U_i\nu\right\|_*^2+o(X).   \tag{11}
~~~

Here are the details. Use the variational formula at width $k n$ with $k=|A|$ for nonempty $A$. The sum density $f$ is admissible there, since $U_i$ preserves positivity and the constant function one. For any admissible density $g$ the objective is

~~~math
       \langle f,g\rangle_*-\tfrac12\|g\|_*^2+
                           \sum_{i\in A} i\int g(U_i h-\bar h).
~~~

The last term is uniformly $o(X)$ by (10) and the cap $kn+kD$. Complete the square and test at $g=f$. The difference between the maximum and the excess is $O(kD)=o(X)$. The [additive width comparison (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) changes the excess by $o(X)$ on returning to width $n$, by $E_{P_A}(n)=O_A(X)$.

Now let $R_i=G_i(T^i)/P(T)$, the product of the $i-1$ nonidentity rotations of $P$, made monic. The same calculation with translates of $\nu,h$ in place of the pushed densities and errors gives

~~~math
       E_{R_i}(n)=\tfrac12\|W_i\|_*^2+o(X),\qquad
          W_i=\sum_{a=1}^{i-1}\nu(\,\cdot-a/i).
~~~

It also gives $`E_{R_uR_v}(n)=\tfrac12\|W_u+W_v\|_*^2+o(X)`$. For the width comparison here, all the rotations used are pairwise coprime. Indeed a common root would identify two original roots under the $uv$-th power, or would require a nonidentity common rotation of orders dividing the coprime integers $u,v$. Each individual rotation has excess $E_P(n)$ by isometry. Apply the common-width resultant inequality to the rotations and average over cyclotomic embeddings, as in [the sorting estimate (5)](one-representative-per-power-fiber-at-a-binary-minimum.md#averaging-the-cost-over-rotations), to get the required $O_{u,v}(X)$ bound.

Since $R_u,R_v$ are coprime integral polynomials, at common width $n+d_{R_u}+d_{R_v}$ the same resultant inequality gives

~~~math
                    E_{R_uR_v}(n)\le E_{R_u}(n)+E_{R_v}(n)+o(X).
~~~

Indeed the degree correction is $o(X)$ and enlarging the two input shift counts by $O_{u,v}(D)$ costs $o(X)$ by decreasing increments. Hence $`\langle W_u,W_v\rangle_*\le o(X)`$. But $`\widehat W_i(l)=(i\,\mathbf1_{i\mid l}-1)\widehat\nu(l)`$, so by coprimality this pairing equals

~~~math
       \|\nu\|_*^2-\|U_u\nu\|_*^2-\|U_v\nu\|_*^2+\|U_{uv}\nu\|_*^2 .
~~~

Apply (11) at the four singletons to prove (9). In particular for any nonempty subset $B$ of the primes, taking $u$ to be the product of all preceding primes and $v$ the next one gives by telescoping

~~~math
             \sum_{p\in B} e_p\ge (|B|-1)e_1+e_{\prod_{p\in B}p}-o(X).
                                                                         \tag{12}
~~~

## Returning to ordinary support

For a fixed subset $A\subseteq\mathcal P$ remove at most one prime to obtain $B$ such that cubing is injective on the roots of every $G_p$, $p\in B$. Indeed the [squarefree classification (7)](composite-powers-at-a-minimizing-multiplier.md#all-collisions-in-one-squarefree-odd-exponent) at $3\prod_{p\in A}p$ allows only one first collision with least prime three. A failure at $3p$ would be such a first collision since the individual primes act injectively. The product exponent is fixed, so its cost condition holds eventually.

For every nonempty $C\subseteq B$ we have

~~~math
                        E_{P_C}(n)\ll Y(C)+o(X)                       \tag{13}
~~~

with an absolute implied constant. We justify that the constant does not depend on the list. At width $n$ use the actual gcd $F$ for remainders modulo $P_C$ as in (4). We proved $F/P_C$ is cyclotomic. The actual excess is $X_F=Y(C)+o(X)$ and $d_F+E_F(n)\ll X_F$. Cubing is injective on the entire nontorsion root set since all the powers at indices $3p$ have disjoint roots for distinct $p$ by the distinct power comparison. Also the cubed polynomial $P_C^{[3]}=\prod_{p\in C}G_{3p}$ is coprime to $P_C$ by the same comparison.

Use the [three residue class identity (5)](../2026-12-18/removing-all-cyclotomic-factors-from-a-small-shift-volume.md#three-residue-classes-remove-the-cyclotomic-contribution). If $T_1,T_2,T_3$ are the cubed layers of $F$ with the successive largest multiplicities in each fiber, it gives

~~~math
                \frac{T_1 T_3 T_2(T^3)}{F T_2^2}
                             =\frac{P_C^{[3]}}{P_C}.
~~~

All cyclotomic multiplicities cancel by the cited identity, and each nontorsion root contributes only in the first layer. The right side is in lowest terms. Interleaving at stride three and orthogonal residue classes bound degrees plus excesses of all factors on the left by $O(X_F)$, and their log measures are at most $3h_F=o(1)$. The [signed quotient estimate (4)](../2026-12-18/removing-all-cyclotomic-factors-from-a-small-shift-volume.md#testing-a-quotient-of-coprime-polynomials) therefore gives $E_{P_C}(n)\ll X_F$ with an absolute constant. This proves (13). The bound holds trivially for the empty set.

Choose $C$ randomly by keeping each member of $B$ independently with probability $1/2$. By (11) and (12),

~~~math
 \begin{aligned}
        \mathbb E E_{P_C}(n)
            &=\tfrac14 E_{P_B}(n)+\tfrac14\sum_{p\in B}e_p+o(X)

            \\ &\ge \tfrac14(|B|-1)e_1-o(X).
 \end{aligned}
~~~

By (7) the full set satisfies $Y(A)\ge Y(C)-o(X)$ for every outcome, since every missing exponent is a new prime. Use (13) and $e_1\gg X$ to get $Y(A)\ge c_1'(|A|-2)X-o(X)$ with absolute $c_1'>0$. Since $X=(1+o(1))Q$, this proves (1).

Finally let $B$ consist of the primes failing (2) with the constant there chosen smaller than half the constant in (1). If $|B|\ge3$, (7) gives $Y(J\cup B)\ge Y(B)-o(X)$ when $J$ consists of primes. When $1\in J$ we need also that adding the index one cannot decrease the excess by more than $o(X)$. To see this repeat the box proof of (6) with target one and the other indices all greater than one. Order the box by **decreasing numerical size**. A predecessor $ir_a=r_b$ now has $r_b>r_a$ and thus comes earlier. The width comparison (4) applies unchanged, and the same argument proves the desired inequality.

By (5), $Y(J)\le C_0|J|X+o(X)$ for an absolute $C_0$. Combining (1) for $B$ with (8) gives

~~~math
              c_2 |B|Q\le C_0|J|X+\tfrac12 c_2|B|Q+o(X),
~~~

where $c_2$ is the constant from (1). This bounds $|B|$ as asserted. Reduce the common constant $c$ in the statement if needed. This proves (2).

## Lists and exponents growing with the index

There is also a uniform estimate with an explicit growing range. It uses a matrix indexed by unordered pairs of primes to control all cancellations in the product simultaneously.

Keep the same retained indices. Put

~~~math
 \Lambda=\ln(1/s),\qquad
 K=\lfloor\min(\Lambda,1/b)^{1/6}\rfloor,\qquad
 k=2^{\lceil\log_2(K^2)\rceil},\qquad
 M'=\frac{\ln Y_{kn}(x)}k,\qquad
 Y'(A)=V(A)-M'\sum_{i\in A}i .
~~~

Allow any set $\mathcal P$ of primes between $5$ and $K$ with no $p\mid\ell-1$ among distinct members. Then for absolute constants $m_0,c_3,C_3>0$, at all sufficiently late retained indices, simultaneously for all such sets,

~~~math
 \boxed{\begin{aligned}
       Y'(A)&\ge c_3 |A| Q
              &&(A\subseteq\mathcal P,\quad |A|\ge m_0),
       \\ V(\{1,p\})-S&\ge p M'+c_3 Q
              &&\text{for all but at most } C_3\text{ primes in }\mathcal P .
 \end{aligned}}                                                       \tag{14}
~~~

The first inequality holds also for $`A\cup\{1\}`$ in place of $A$. In particular the number of extra contributions in (14) can tend to infinity by using the primes in $[K/2,K]$.

### Uniform estimates at the longer width

We have $D\ll X/\Lambda$ by the codimension estimate (3) cited above, $K^4b=o(1)$ and $K^4/\Lambda=o(1)$. All products of at most four primes from $\mathcal P$, with repetitions, therefore satisfy the injectivity and coprimality bounds used for (9), with $e_i\ll X$ uniformly. The [unchanged polynomial at longer widths](the-loss-at-many-strides-of-the-same-minimizing-word.md#a-polynomial-valid-over-the-whole-range-of-widths) applies through width $kn$ since $k$ is eventually below the stride cutoff there. Thus the gcd bound at $kn$ and the later-width estimate (24) used above give

~~~math
             0\le M'-nH\ll X(1+\ln k)/k=o(X/K).                     \tag{15}
~~~

The entire partition at this width lifts by the [norm comparison](long-blocks-and-all-prime-strides-outside-sparse-drop-windows.md#counting-the-long-words-at-the-same-multiplier).

For $`A\subseteq\mathcal P\cup\{1\}`$ of size $m\ge1$ take $F$ now to be the actual gcd of the native joint reading at width $n$. As in the [joint bounds (6)–(7)](the-loss-at-many-strides-of-the-same-minimizing-word.md#the-joint-bounds), we have $P_A\mid F$ by inserting zeros through width $kn$. The individual recurrence estimates give $V(A)\le n h_A+C mX$. The rate tends to zero since $h_A\le mKs$. Consequently

~~~math
        X_F=V(A)-nh_F\le C mX,\qquad d_F+E_F(n)\ll X_F .
~~~

The quotient argument for (4) again makes $F/P_A$ cyclotomic. Indeed $E_{P_A}(n)+d_{P_A}\ll mX$ by the same common-width calculation, so a nontorsion root of the quotient would give $S\ll mX=o(S)$ with absolute constants. This proves

~~~math
                    Y'(A)=X_F+o(mX),\qquad X_F\ll mX .                 \tag{16}
~~~

### Uniform quadratic estimates

Use the same density $\nu$ as in (10). We have $n\bar h\ll X/\Lambda$. For a set $I$ of $m\le K+1$ distinct indices which are products of at most two primes in $\mathcal P$, including the empty product, the calculation of (11) gives

~~~math
 \left|E_{P_I}(n)-\tfrac12\left\|\sum_{i\in I}U_i\nu\right\|_*^2\right|
                         \ll m^2 K^2 X/\Lambda .                     \tag{17}
~~~

Indeed at width $mn$ the integrated errors sum to $O(m^2 K^2 n\bar h)$. The degree cost is $O(mD)$. At width $n$ the common-width inequality gives $E_{P_I}(n)\ll mX$ since the terminal correction is at most $m^2 D K^2 s$. The additive width comparison from $n$ to $mn$ costs $O(m(1+\ln m)X/\Lambda)$ since $\ln(n/(mD))\gg\Lambda$. This proves (17). In particular for any two distinct such indices $i,j$, the resultant inequality on $G_i,G_j$ at common width $n+2D$ gives

~~~math
                \langle U_i\nu,U_j\nu\rangle_*
                                   \ll K^2 X/\Lambda                  \tag{18}
~~~

as a **one-sided** bound. The input shift counts grow by $D$, costing $O(D X/n)$ by decreasing increments, and the degree correction is $O(DK^2s)$.

Inequality (9) still holds uniformly for coprime products $u,v$ of at most two primes each. For detail, apply the resultant inequality to $R_u,R_v$ at common width $(u+v)(n+D)$. The three shift counts are the common width minus the respective degrees. At each count the translated densities used for (9) fit the cap, the integrated error is $O((u+v)^2 n\bar h)$ and the degree cost is $O((u+v)D)$. The terminal correction is $O((u+v)^2 Ds)$. All are $o(X)$, giving $`\langle W_u,W_v\rangle_*\le o(X)`$. For the singleton $uv$ the pushforward error is $O(uv n\bar h+D)=o(X)$, so (9) follows without enlarging any shift count.

### Charging all unordered pairs

Take $B\subseteq\mathcal P$ of size $m\ge4$. For each $p\in B$ form the row $`pB=\{pq:q\in B\}`$. We claim

~~~math
            \sum_{p\in B} E_{P_{pB}}(n)
                        \ge\sum_{p\lt q\text{ in }B}e_{pq}-o(m^2 X).      \tag{19}
~~~

Associate to each unordered pair (including loops) the vector $z_{pq}=U_{pq}\nu$. All labels of unordered pairs are distinct by unique factorization. In the sum of the squared row norms $`\sum_p\|\sum_{q\in B}z_{pq}\|_*^2`$, every off-diagonal squared norm occurs twice and every loop once. A cross term for two different pairs occurs once if they share a vertex, and otherwise is absent. Compare with the squared norm of the sum of all distinct vectors, which is nonnegative. The omitted cross terms are bounded above in total by $O(m^4 K^2 X/\Lambda)=o(m^2X)$ by (18). The extra copy of each off-diagonal squared norm remains. This gives (19) by (17), since its row errors total $O(m^3 K^2 X/\Lambda)=o(m^2 X)$.

For two disjoint pairs $p,q$ and $r,t$ the uniform version of (9) gives $e_{pq}+e_{rt}\ge e_1-o(X)$. Every unordered pair of distinct members has the same positive number of disjoint partners. Averaging therefore gives

~~~math
                     \sum_{p\lt q\text{ in }B}e_{pq}
                                 \gg m^2 X .
~~~

On the other hand $P_{pB}$ is exactly the first powered layer of $P_B$ at $p$. Interleaving at block width $2n$ and the additive width comparison give

~~~math
         E_{P_{pB}}(n)
              \le E_{P_B}(2pn)+mD\,p h_B
              \le E_{P_B}(n)+o(mX),
~~~

using $E_{P_B}(n)\ll mX$, $h_B\le mKs$ and $\ln(n/(mD))\gg\Lambda$. Combining with (19) yields

~~~math
                   \boxed{E_{P_B}(n)\gg m X.}                        \tag{20}
~~~

### From the matrix estimate to (14)

For an arbitrary $`A\subseteq\mathcal P\cup\{1\}`$ first discard the index one if present. The product of the remaining primes may be far above the range of the squarefree classification. Nevertheless at most one of these primes can have a collision at $3p$. Indeed two such primes would contradict uniqueness of the first collision with least prime three at exponent $3pq$, where $`3pq\,X/S=o(1)`$. Discard this one prime too if present, obtaining $B$.

For the actual $F$ from (16), divide out the at most two discarded factors $G_i$. Each has degree plus excess $O(X)$, so the quotient bound gives

~~~math
         F'=P_B(F/P_A),\qquad
                     d_{F'}+E_{F'}(n)\ll X_F+X .
~~~

The cubic argument of (13) now applies directly to $F'$ since its only extra factors are cyclotomic. The indices $3p$ are in the distinct-power range, and injectivity on each cubed factor follows from the choice of $B$. Thus $E_{P_B}(n)\ll X_F+X$. For sufficiently large absolute $|A|$ the $O(X)$ term is absorbed by (20). Equation (16) proves the first part of (14), including with the index one adjoined.

For the second part, suppose a fixed large number $l$ of primes fail its inequality, and collect those primes in $B$. On every fiber of the ordinary reading each $p$-reading has at most $`\exp(V(\{1,p\})-S+o(X))`$ values by the sumset argument above, now applied to the native pair and reduced to the prime. Its error is $o(X)$ uniformly since the pair rate is $O(Ks)$ and $X_F=O(X)$ by (16). Multiplying the fiber bounds gives

~~~math
              Y'(B\cup\{1\})\le S-M'+lc_3 Q+o(X).
~~~

Choose $c_3$ in the second assertion smaller than half the constant in the first, and $l$ sufficiently large, recalling $S-M'=(1+o(1))Q$. The first assertion then gives a contradiction. Decreasing the common $c_3$ if necessary proves (14).

## Almost all the individual determinant excesses add

In a slower growing range the coefficient in (20) can be made asymptotically exact, and the total pairwise resultant cost must be negligible. Write $L=\min(\Lambda,1/b)$ and assume

~~~math
           B\subseteq\mathcal P,\qquad m=|B|\to\infty,\qquad
                         \max B\le \exp(\sqrt{\ln L}).
~~~

Then

~~~math
 \boxed{\displaystyle
          E_{P_B}(n)=(1+o(1))m e_1,\qquad
                \sum_{p\lt q\text{ in }B}
                     \ln|\mathop{\mathrm{Res}}(G_p,G_q)|=o(mX).}        \tag{21}
~~~

Fix integers $r,l\ge2$. Every product of a bounded number of our primes is now $L^{o(1)}$. Consequently the uniform argument of (9) works also for all coprime products of up to $rl$ primes each. In (17) and (18) the errors are $O(L^{-1+o(1)} X)$ for lists of at most $m$ products of up to $r$ primes each. Indeed the factors $K^2$ used there can be replaced by the maximum index in those estimates. The same error is negligible even after summing over $O_{r,l}(m^{2r})$ terms.

For each $(r-1)$-element subset $U$ of $B$, write $a_U=\prod_{p\in U}p$ and take the row $a_U B$. Every squarefree product of $r$ members occurs in $r$ rows. A product with a repeated prime occurs in precisely one row. Two distinct rows have at most one common index, since the union of their underlying subsets has at least $r$ elements and determines any shared product. Thus any cross term occurs in at most one row. Comparing again with the squared norm of the sum of all distinct vectors and using (18) on the omitted terms gives

~~~math
      \sum_{|U|=r-1} E_{P_{a_U B}}(n)
          \ge (r-1)\sum_{\substack{R\subseteq B\\ |R|=r}} e_{a_R}
                              -o(m^r X).
~~~

Here $a_R$ denotes the product over $R$ as well.

Choose $l$ disjoint $r$-subsets of $B$. Their products are pairwise coprime, so the argument of (12) gives a sum of the corresponding $e_{a_R}$ of at least $(l-1)e_1-o(X)$. Average over all such choices to obtain

~~~math
         \sum_{|R|=r}e_{a_R}
            \ge \binom mr\left((1-1/l)e_1-o(X)\right).
~~~

Each row on the left of the previous inequality costs at most $E_{P_B}(n)+o(mX)$ by interleaving at $a_U$, just as for (20). For this step $\ln a_U=o(\Lambda)$ and $a_U h_B=o(1)$. Dividing by the number of rows therefore gives

~~~math
          E_{P_B}(n)\ge
            (1-1/r)(1-1/l)(m-r+1)e_1-o(mX).
~~~

Since $e_1\gg X$, take the limit inferior first and then take $r,l$ arbitrarily large.

For the other direction, interleaving the single polynomial $P$ gives $e_p\le e_1+o(X)$ uniformly over $p\in B$. Adjoin the $G_p$ successively at common width $n+mD$, now keeping all resultant terms in the common-width inequality. The total degree correction is at most $mD h_B=o(mX)$. The increase in each input excess from the extra shifts is $O(mD e_p/n)=o(X)$. Multiplicativity of the resultant gives

~~~math
         E_{P_B}(n)+\sum_{p\lt q\text{ in }B}
                           \ln|\mathop{\mathrm{Res}}(G_p,G_q)|
                          \le m e_1+o(mX).
~~~

Every term of the sum is nonnegative by integrality and coprimality. This proves (21).

The determinant asymptotic uses small $s,b$ alone. The unchanged polynomial through the longer widths is needed for the passage to the ordinary counts in (14). Neither estimate bounds the accumulation of the remaining losses.

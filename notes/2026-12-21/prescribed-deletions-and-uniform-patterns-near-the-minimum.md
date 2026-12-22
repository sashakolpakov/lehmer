# Prescribed deletions and uniform patterns near the minimum

Let $p$ have bit length at least $n$, let $`x\in\mathbb F_p^\times`$ have order at least $n$, and put $`v_i=x^i`$ for $`0\le i<n`$. Use natural logarithms. Let $`S_m`$ be the log number of distinct binary subset sums on the first $m$ sites at this same pair. Write

~~~math
 s=S_n/n,\quad T=\ln(1/s),\quad Q_n=2S_n-S_{2n}.
~~~

Let $`h_n`$ be the least positive log Mahler measure for algebraic units of degree at most $n$. For an absolute $\eta>0$ assume $`s\le(1+\eta)h_n`$ and $s$ sufficiently small. Define

~~~math
 W=\frac{s^{1/3}}{T}\left(\min\{s-h_n,Q_n/n\}+s^4\right).
~~~

In particular $s^6\ll W\ll s^{4/3}/T$. The term $s^4$ allows a short proof with fixed moments.

## What one learns after erasing specified positions

Delete **any prescribed** set $F$ of at most $c/s$ sites of the middle half $[n/4,3n/4)$, where $c>0$ is an absolute constant. Put independent fair bits on the remaining sites and let $Y$ be their sum with weights $`v_i`$. Write $C(y)$ for the number of such words at $y$. Choose $k\ge1$ middle sites $D$ before drawing the bits.

* For every $L\ge1$, even if $D$ meets $F$,

~~~math
 \boxed{\displaystyle
  \mathbb E\left(1-\min_{a\in[-L,L]^D\cap\mathbb Z^D}
            \frac{C(Y+\sum_{i\in D}a_i v_i)}{C(Y)}\right)^2
                     \ll k^2L^2 W.}                                  \tag{1}
~~~

* Suppose $D$ is disjoint from $F$. Write $`X_i`$ for twice the bit minus one. When $k\le T s^{-5/6}$ and $k\sqrt W$ is sufficiently small, for every $\lambda>0$,

~~~math
 \boxed{\displaystyle
   \Pr\left(\max_{e\in\{-1,1\}^D}
     \big|2^k\Pr(X_D=e\mid Y)-1\big|>\lambda\right)
                  \ll s^6+\frac{k^2 W}{\lambda^2}.}                  \tag{2}
~~~

If $F$ is empty the squared maximum has expectation $O(k^2 W)$. All choices of $F,D$ are made before sampling. The same estimates hold on also revealing independent bits at the deleted sites and including them in the observed sum, by subtraction.

For dyadic lengths $n=2^j$ let $`s_j`$ be the minimum of $s$ over $n$-bit primes and eligible multipliers and let $`T_j=\ln(1/s_j)`$. **If uniform exponential growth fails**, then outside a set of $j$ of density zero every minimizing pair satisfies, for every fixed positive function $\omega(t)\to0$,

~~~math
 \begin{gathered}
      |F|\le c/s_j,\qquad k\le\omega(T_j)T_j s_j^{-5/6}
       \\ \Longrightarrow\qquad
       \max_e\big|2^k\Pr(X_D=e\mid Y)-1\big|=o_{\Pr}(1)
                          \quad(D\cap F=\varnothing).
 \end{gathered}                                                       \tag{3}
~~~

The exceptional set may depend on $\omega$. The same conclusion for the loss in (1) holds with $kL$ in place of $k$. These statements include $`k\le s_j^{-5/6}`$. A fixed chance of a fixed relative deviation for even one prescribed choice at each of a set of indices of positive upper density would suffice for a positive growth rate. We do not yet have this lower bound.

## A bit tested at a small sampling probability

Write $`J_i(q)`$ for the expected mutual information about a single fair bit, at middle site $i$, in its sum with the bits on an independent mask of density $q$ on the other sites. The mask is known. We first show

~~~math
       J_i(q)\ll \frac{\ln(2/q)}q W
                     \qquad(s^{9/10}\le q\le1).                     \tag{4}
~~~

At every $`0<q\le1`$ we also have $`J_i(q)\le2s/q`$ by the [masked endpoint argument (4)](deletions-and-disjoint-windows.md#information-from-one-color), which works for arbitrary real mask probabilities.

Here are the details needed to make the constants in the [terminal width proof (3)–(7)](a-larger-range-for-the-box-of-middle-powers.md#paying-for-a-random-mask-at-the-terminal-width) uniform. First work at its unit with log measure $H\asymp s$, $J=\ln(1/H)$ and pre-substitution degree $d$. In fitting the width use

~~~math
 X_1=C(X_0+ns^4),\quad X=X_1/a_0,\quad B=X_1/d,\quad
 u=64A_0X_1/n,\quad K=\ln(1/u),
~~~

where $`a_0`$ is the substitution factor and $`X_0`$ is the native excess $n(s'-H)$ at rate $s'$ upstairs. Then $J\le K\le 5J$, $B\gg H^{-1/3}J$ and the hypotheses (3) there still hold by the same proof. In the terminal calculation below write $`d_0=d/a_0`$, and use $P$ for the polynomial after removing the substitution. We claim at the resulting width $`N\asymp n/a_0`$ that

~~~math
 \mathcal H_N^P(1)-\mathcal H_N^P(q/2)
       \ll X H^{1/3}/J + d_0\ln(2/q).                              \tag{5}
~~~

Here $\mathcal H$ is the expected entropy of the masked sum with the mask known.

Use the [two minimizations and notation (6)–(8)](the-binary-support-at-the-width-of-the-determinant-excess.md#two-minimizations-with-different-thresholds) at

~~~math
       \tau=\epsilon q/K,\qquad v=\tfrac12\ln\tau+C_0 .
~~~

The constants are chosen as in that proof, with $\epsilon$ small and fixed. We have $H=o(\tau)$, $u\le H$ and $`|v|\le(0.45+o(1))K`$. At the first minimization the width $m\asymp \tau X/u$ satisfies $\ln(m/X)\ge(0.1-o(1))K$. Consequently the initial degree is $O(X/K)$ by the same disjoint bases argument applied to the extra factor, with $\ln(m/\deg Q)\gg K$. At the second minimization the possibly negative degree term costs $O(X)$ by this bound. The terminal polynomial $R=PA$ thus still satisfies $`E_R(N-\deg R)\ll X`$, $`H_A\ll u/A_0`$, and $`E_A(N)\ll X`$. The constants in the first two bounds are independent of sufficiently large fixed $`A_0`$. Taking $`A_0`$ and the degree cutoff constant sufficiently large keeps $A$ cyclotomic by the argument following (8) there.

We give the absorption of the larger negative term explicitly. Let $a=\deg A>0$, $`Y_A=E_A(N)`$ and $g=N-\deg R$. Set

~~~math
 b=\left\lceil\max\{N H^{1/3}/J,\ a u^{-0.95}\}\right\rceil .
~~~

Since $a\ll X/K$, $\ln(N/a)\ge K+\ln K-O(1)$, $b=o(N)$ and $\ln(b/a)\ge\frac12\ln(N/a)$. The [mixed term proof (11)](the-binary-support-at-the-width-of-the-determinant-excess.md#quantitative-removal-of-the-cyclotomic-part) at $w=g-b$ applies without change. Keep $`E_A(b)`$ intact in the test for $`E_R(g)`$. With $\sigma=1+HB+\sqrt{HBJ}$ this gives

~~~math
 E_A(b)-(H-v)a
    \le O_\xi\left(\sqrt{d_0\sigma Y_A}+d_0\sigma\right)
        +O\left(\xi aJ+d_0Y_A/N+a+X(a+b)/N\right),
~~~

where $\xi$ is the small constant in the prime stride range and the second implied constant is independent of it. We used concavity for $`E_P(N-d_0)-E_P(w)`$. The disjoint bases of $A$ give $`E_A(b)\ge(a/2)\ln\lfloor(b+a)/a\rfloor\ge0.475aK`$ because $`H_A=0`$. Also $`E_A(b)\gg Y_A`$ by the width comparison. Thus the left side dominates a fixed positive multiple of $`Y_A`$. Take $\xi$ small and absorb the square root by paying $`O_\xi(d_0\sigma)`$. Since $Xb/N\ll X H^{1/3}/J+a u^{0.05}$ and $`d_0\sigma\ll X H^{1/3}/J`$, the result is

~~~math
 Y_A + S_N(A) + a K \ll X H^{1/3}/J,\qquad
               F_R(N)\ge F_P(N)-O(X H^{1/3}/J).
~~~

Here $`S_N(A)`$ denotes the log count of binary remainders. The last two estimates follow as in (10) there from the volume upper bound and the mixed term at $w=g$. For $A=1$ they are immediate.

The [weighted integral proof (12)–(13)](a-fixed-point-for-the-weights-at-the-square.md#growing-on-both-sides) still applies since the initial width is $O(N\tau)$, $`F_R(N)=O(N\tau)`$, and hence the endpoint projections have squared lengths $O(\tau)$. The weight averages remain at most $5/4$. For Gaussian exponent $q$ instead of a fixed exponent, the initial and quotient lattice sums have rescaled exponents at least $`c_1 q/\tau`$, with $`c_1>0`$ absolute. Each new phase has variance parameter $`U_K\ll\tau`$ in the notation of that proof, so the discarded Gaussian mass is also $`O(e^{-c_2 q/\tau})`$. These estimates use only $q/\tau\to\infty$. Thus in the [random mask integral](a-larger-range-for-the-box-of-middle-powers.md#paying-for-a-random-mask-at-the-terminal-width) the total log error is $`O(N e^{-c_3 q/\tau})=O(N u^2)`$ upon fixing $\epsilon$ small. The full Gaussian costs $`O((d_0+a)\ln(2/q))`$ in log. Since $aK\ll X H^{1/3}/J$, this proves (5) by removing $A$ as before.

Divide (5) by $Nq/2$ using concavity and the placement of every offset at the specified site. Since $`X/N\ll X_1/n`$, this bounds the information by $`O((X_1/n)(s^{1/3}/T)\ln(2/q)/q)`$. The [prime comparison after (7)](a-larger-range-for-the-box-of-middle-powers.md#the-prime-estimate) gives $`X_1/n\ll\min\{s-h_n,Q_n/n\}+s^4`$, proving (4).

## Parities on a forced set of live sites

Take a set $M$ of at most $2c/s$ prescribed middle sites. Put independent fair bits on $M$ and on an independent random mask of density $t$ on its complement, with $t=1$ or $1/2$. Denote by $\mathcal Y$ the mask and the sum. For $A\subseteq M$ put

~~~math
   \chi_A(e)=\prod_{i\in A}e_i,\qquad
   m_A=\mathbb E(\chi_A(X)\mid\mathcal Y),\qquad j=|A|.
~~~

For $j\ge1$, with $`m_*=\lfloor s^{-7/8}\rfloor`$, we have

~~~math
 \begin{aligned}
   \mathbb E m_A^2&\le (C j\ln(2j) W)^j &&(1\le j\le m_*),
   \\ \mathbb E m_A^2&\le (C j s)^j &&(\text{all }j),
   \\ \|m_A\|_{36}&\ll s^{2j/3} &&(1\le j<20).
 \end{aligned}                                                       \tag{6}
~~~

In proving upper bounds for these norms, we may thin $M\setminus A$ to density $t$ and reveal the bits thus omitted. This gives more information and the revealed summands can be subtracted. All sites off $A$ are now treated alike.

For the first two bounds assign each site outside $A$ independently to a color indexed by $A$, with probability $t/j$ per color and omitted otherwise. The mask is the union of the colors. Add each target bit to its own color sum. The [product estimate for parities (7)](deletions-and-disjoint-windows.md#the-parity-on-any-prescribed-sites) gives

~~~math
       \mathbb E m_A^2\le\left(2e\max_{i\in A}J_i(t/j)\right)^j .
~~~

Indeed the readings determine the sum and are independent for fixed colors. The squared prediction of a sign from one reading is at most twice its information. These squared predictions averaged over the bits decrease as the color masks grow, so their product averaged over colors is bounded by the product of the averages. Excluding the other $j-1$ targets costs at most $e$ on each average by conditioning. Now apply (4) when $`j\le m_*`$ and the elementary bound in general.

For the last line take $r=\lceil s^{-2/3}\rceil$ colors **per target**, each with probability $t/(jr)$. For target $i$ let $`U_{il}`$ be the predicted sign from its bit added to the sum of color $(i,l)$, given the coloring. Set $`V_i=r^{-1}\sum_l U_{il}`$. With the extra thinning information included, the posterior parity is the conditional expectation of $`\prod_{i\in A}V_i`$. In fact for each choice of one color per target, reporting the chosen readings and all unused color sums gives the product of the chosen predictions and determines the observed sum. Average over the choices.

At fixed coloring write $`\delta_{il}=\mathbb E U_{il}^2`$. By (4) and the same exclusion bound, $`\mathbb E_{\rm colors}\delta_{il}\ll r T W`$. Given the true target signs and the coloring, the entries in one row are independent, with conditional means $`X_i\delta_{il}`$ and second moments at most $`2\delta_{il}`$. This follows by conditioning on a single fair sign and using $`\mathbb E X_i U_{il}=\delta_{il}`$. Thus each exponential moment at $1$ or $-1$ is at most $`1+C\delta_{il}`$ by Taylor on $[-1,1]$. These upper bounds decrease as the corresponding masks grow. The [separate averaging argument](deletions-and-disjoint-windows.md#a-shared-collection-of-disjoint-changes) yields

~~~math
          \mathbb E e^{r|V_i|}
                \le 2\exp(C r^2 T W)\ll1.
~~~

Hölder over the $j$ rows gives $`\|\prod V_i\|_{36}\le\prod_i\|V_i\|_{36j}\ll r^{-j}`$. Conditional Jensen proves (6).

## Dividing by the probability of the revealed pattern

Let $F\subseteq M$ be the sites to be deleted and introduce an independent uniform sign vector $e$ on $F$. Define

~~~math
  g(e)=2^{|F|}\Pr(X_F=e\mid\mathcal Y)=\sum_{B\subseteq F}m_B\chi_B(e),
  \qquad
  h_A(e)=\sum_{B\subseteq F}m_{A\cup B}\chi_B(e)
                  \quad(\varnothing\ne A\subseteq M\setminus F).
~~~

The actual joint law of $`(\mathcal Y,X_F)`$ has density $g$ relative to this independent experiment. In the actual law $`h_A/g`$ is the prediction of $`\chi_A(X)`$ given $\mathcal Y$ and $`X_F`$. We show

~~~math
                    \Pr_{\rm actual}(g<1/2)\ll s^6.                  \tag{7}
~~~

It suffices to use the independent law since $`g<1/2`$ on the event. For $`1\le j<20`$ the degree $j$ part of $g$ has norm in $L^{36}$ bounded by

~~~math
                    C_j \left(\sqrt{|F|}\,s^{2/3}\right)^j
                        \ll s^{j/6}.
~~~

To see this, expand the 36th power. Each contributing tuple of sets uses at most $18j$ distinct sites since each must occur evenly often. There are $`O_j(|F|^{18j})`$ such tuples for nonempty $F$, and Hölder with (6) bounds each expectation. For $j\ge20$ use orthogonality in $e$. The total squared norm in $L^2$ of these degrees is at most

~~~math
   \sum_{20\le j\le m_*}(C |F| T W)^j
      +\sum_{j>m_*}(C |F|s)^j
       \ll s^{20/3}+2^{-m_*}.
~~~

Here and below choose $c$ sufficiently small. Applying Markov to the low and high degree sums separately proves (7).

For $`l=|A|\ge1`$ orthogonality also gives

~~~math
 \mathbb E_{\rm independent}h_A^2
    =\sum_{B\subseteq F}\mathbb E m_{A\cup B}^2
    \ll (C l\ln(2l)W)^l+2^{-m_*}.                                   \tag{8}
~~~

Indeed for $`j=l+b\le m_*`$ use
$(j\ln(2j))^j\le C^j(l\ln(2l))^l(b\ln(2b))^b$, with last factor one at $b=0$. This follows from $j^j/(l^l b^b)\le2^j$ and $\ln(2j)/\ln(2l)\le j/l$ with the same inequality for $b$ when positive. Summing the $b$ terms costs at most $`\sum_{b\ge0}(C |F| T W)^b`$. For $`j>m_*`$ sum over all size-$`j`$ subsets of $M$, giving the second geometric bound as above.

## Applying the two bounds

For a middle target $i$ take $`M=F\cup\{i\}`$ and $t=1/2$, and reveal $`F\setminus\{i\}`$. In (7) and (8) use this revealed set in place of $F$ and $`A=\{i\}`$. We obtain

~~~math
    \mathbb E_{\rm actual}(h_A/g)^2
       \le \Pr_{\rm actual}(g<1/2)
                    +2\mathbb E_{\rm independent} h_A^2\ll W .
~~~

After subtracting the revealed bits this is the squared prediction of the target from its sum with a half mask off $`F\cup\{i\}`$. The squared Hellinger distance between the two possible laws given the mask is bounded by twice the squared prediction averaged over outputs, by $2(1-\sqrt{1-z^2})\le2z^2$. If $i$ is live one may add its independent noise back to this half mask, which only decreases the distance. Splitting the sites outside $F$ into two random colors and using the [fiber intersection inequalities (3)–(4)](the-multiplicities-on-an-entire-box-of-middle-powers.md#an-intersection-on-each-fiber) proves (1), including for shifts at deleted sites.

For (2) take $t=1$ and $M=F\cup D$, of size at most $2c/s$ for small $s$. Reveal $`X_F`$ and subtract the known summands. The remaining word and its sum are independent of $`X_F`$, so this gives exactly the stated conditional law. By inversion on the sign cube the maximum relative error is at most $`\sum_{\varnothing\ne A\subseteq D}|h_A|/g`$. On $g\ge1/2$ its norm in $L^2$ of the actual law is at most

~~~math
 \sqrt2\sum_{\varnothing\ne A\subseteq D}\|h_A\|_{2,\rm independent}
 \ll \sum_{l=1}^k\left(C k\sqrt W\sqrt{\frac{\ln(2l)}l}\right)^l
            +2^{k-m_*/2}
 \ll k\sqrt W .
~~~

Here $\binom kl\le(ek/l)^l$, $`k=o(m_*)`$ and $W\gg s^6$. This proves (2) by (7), including the extra claim when $g=1$ identically.

Finally write $`\sigma_j`$ for the minimum rate at nontorsion units at length $2^j$. On the [regular indices used in (8)](a-larger-range-for-the-box-of-middle-powers.md#summing-at-the-original-minima), use a native unit with exactly the same labeled partition. All masked predictions in the proof depend only on this partition. In the proof of (4) we can use $`X_0/n\ll \sigma_j-\sigma_{j+1}`$ by the two-block comparison at this unit. Thus (1)–(2) hold with

~~~math
       W=\frac{s_j^{1/3}}{T_j}
              \left(\sigma_j-\sigma_{j+1}+s_j^4\right).
~~~

For (1) the transfer is at the level of bit predictions, before testing arbitrary integer shifts. The [dyadic summation following (8)](a-larger-range-for-the-box-of-middle-powers.md#summing-at-the-original-minima) gives $k^2 W=o(1)$ in the asserted range off a density-zero set. The new floor contributes at most $`O(T_j s_j^{8/3})=o(1)`$. This proves (3) and the assertion for shifts.

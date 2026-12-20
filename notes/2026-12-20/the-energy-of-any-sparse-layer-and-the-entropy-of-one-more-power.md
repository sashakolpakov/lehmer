# The energy of any sparse layer and the entropy of one more power

We bound the additive energy of successful sets by one entropy increment. Both quantities are measured at the given prime. This works at arbitrary even sizes in the sparse range, without a search for a polynomial.

## A finite experiment

Use $x\ne0$ in an odd prime field and $m$ consecutive powers starting at exponent zero. For an even $l$ put $K=2l\le m$. Let $\mathcal G$ be the indicator vectors of the $l$-sets of positions admitting a signing of their powers with zero sum and equally many signs of either kind. Set

~~~math
 E=\#\{a+b=c+d:a,b,c,d\in\mathcal G\},\qquad
        A=\left(\frac{E}{\binom ml^2}\right)^{1/K} .
~~~

The equality is in $\mathbb Z^m$. The elementary upper bound on $A$ is two.

Choose $L>0$ and a small $\delta>0$. Use probabilities

~~~math
              p=e^{-L/\delta},\qquad q=\frac{\delta K}{pm},
                    \qquad 0\lt p\le1/2,\quad q\le1 .
~~~

At each position have two independent availability flags of probability $q$, one per sign. At each available sign toss an independent coin of probability $p$. If it comes up one add that signed power. Let $F_j$ be the entropy in nats of the sum modulo the prime on the first $j$ positions **given the flags**. Keep $p,q$ the same at both widths and put

~~~math
                D=\frac mK(F_m-F_{m-1}).
~~~

Thus $D$ uses only finite sums and probabilities. It is at most $2(L+\delta)$ by charging the two new coins their binary entropies when available.

**Theorem.** For each fixed $L>0$ and $\epsilon>0$, for every sufficiently small fixed $\delta>0$, all sufficiently large even $l$ with $l/m$ sufficiently small satisfy

~~~math
                       \boxed{ A D\le\ln2+\epsilon .}                \tag{1}
~~~

The cutoffs may depend on the fixed parameters. The statement is uniform in the prime and $x$, including when there are repeated powers. The [all-prime layer bound](a-sharp-upper-bound-for-layer-energy-on-every-set-of-powers.md) will also give sharpness in the limit under failure of uniform growth.

Here is a consequence with fixed numerical slack. Assume $g=|\mathcal G|$ satisfies

~~~math
             g\ge e^{-1.001l}\binom ml,\qquad D\ge 1.01 .
~~~

Then, in the range of (1) at $\epsilon=0.0005$,

~~~math
       \boxed{\displaystyle 2^l E\le 7^l g^2.}                       \tag{2}
~~~

Indeed $(E/g^2)^{1/K}\le e^{1.001}(\ln2+0.0005)/1.01<\sqrt{7/2}$. In the [rarest-layer problem](the-additive-energy-of-the-rarest-successful-layer.md#an-integer-inequality) the size hypothesis on $g$ holds along the sequence forced by failure. The missing step for using (2) is a uniform lower bound on the increment, or another argument in the range of smaller increments.

## How to charge an arbitrary set of positions

We first formulate a more general estimate for a list of $m$ labels in any finite vector space over an odd prime field. The allowed positions need not fill an interval. Use $K,p,q$ as before. For a set $I$ of positions choose one sign arbitrarily at each site. Take $b$ independent flag and coin pairs at each chosen sign, with probabilities $q,p$, all independent. Let $Y_I$ be their sum and $N$ the flags. Suppose for all sets and sign choices

~~~math
      \mathsf H(Y_I\mid N)\ge d\frac{K}{m}|I|-o(K),\qquad
                           0\le d\le d_0 .                            \tag{3}
~~~

Here $d$ may vary by input, $b$ is a fixed positive integer, $d_0$ is fixed, and the error is uniform as $K\to\infty$, $K/m\to0$ at fixed parameters. We will prove

~~~math
                       A d\le\ln2+\epsilon                            \tag{4}
~~~

eventually, for every sufficiently small fixed $\delta$ depending only on $L,b,d_0,\epsilon$.

For (1) take $b=2^h$ with $h$ a sufficiently large fixed integer. The two-sign conditional entropy $F(I)$ is increasing and submodular in the sites. For fixed flags the entropy increment contributed by an independent new summand equals its mutual information with the resulting sum, decreasing under independent addition. Average over the flags. In the natural order on $I$ every increment is at least the increment at the corresponding site in the full list. Those increments decrease with the site index by translation of positions, since multiplication by $x$ is invertible. Consequently $F(I)\ge |I|(F_m-F_{m-1})$.

For the chosen signs write $G_j(I)$ for the corresponding one-sign entropy with $j$ copies. For three independent sums $X,Y,Z$ with $j$ copies each, the pair $(X+Z,Y+Z)$ determines $X-Y$. Even given the latter it retains at least the entropy of $Z$ by conditioning further on $X,Y$. With all flags revealed, $X-Y$ has entropy at least $F(I)$ since each position has at least one independent trial of each sign. We obtain

~~~math
    2G_{2j}(I)\ge F(I)+G_j(I),\qquad
                    G_b(I)\ge(1-1/b)F(I).
~~~

Thus (3) holds with $d=(1-1/b)D$ and $d_0=2(L+1)$ for $\delta\le1$. Use (4) with a smaller tolerance and choose $b$ sufficiently large before $\delta$. This proves (1) once we establish (4).

## A uniform bound for prescribed targets

Let $k/K\to1$. For any target $y$ comprising a prescribed sum and an integer balance let $T_y(V)$ count the signings on $V$ attaining both. Fix

~~~math
           a=1/\ln2,\qquad r=2a,\qquad t=r-2,\qquad
                       Z=\sum_{|V|=k} T_y(V)^r .
~~~

We may restrict to $d$ bounded below by a fixed positive constant since $A\le2$. For any fixed $\omega>0$, with $\delta$ sufficiently small, the estimate we need under (3) is

~~~math
   \frac{\ln Z}{k}
       \le \ln\frac{2m}{dK}+(r-2)\ln2-\ln a+\omega                  \tag{5}
~~~

eventually and uniformly in $y$. We use $\ln0=-\infty$. In proving the estimate we may assume $\ln Z\ge k\ln(m/K)-C K$ for a sufficiently large fixed $C$ depending on $d_0$. Otherwise (5) is immediate.

Use the [three-signing argument (5)–(10)](the-real-moments-between-one-and-three-signings.md#entropy-of-the-ordered-signings). We give the changes that make it work with an arbitrary list. Sample a $k$-set with probability proportional to $T_y^r$, order it uniformly and draw three conditionally independent uniform signings attaining $y$. Let $W^{(j)}$ be the ordered position and sign word in its first $j$ rows, and $W=W^{(3)}$. We have

~~~math
       \ln(k!Z)=(1-t)\mathsf H(W^{(2)})+t\mathsf H(W)
                                          \ge k\ln m-O(K).
~~~

Use a prefix $U$ of length $b'$ and a following block $B$ of length $v$ with $b'+v\le k/2$, $b'\le\kappa v$, $v/K=\theta$ bounded away from zero for fixed $\kappa>0$, and a drop at most $\kappa$ in next-letter conditional entropy across $B$. The construction by adjacent geometric intervals applies by the last entropy bound and exchangeability. It gives a lower bound on $\theta$ depending only on $\kappa,C$. Let $P_U$ be the conditional next-letter law given $U$.

The sum vector $S_j(B)$ of the block in the first $j$ rows is determined both by the block and by the prefix and remaining suffix since the totals are given. Hence its entropy conditional on $U$ is at most the mutual information of block and suffix given $U$. This is $O(K)$ by the entropy deficit of the full word against $k\ln(8m)$, using subadditivity for the three groups. This observation replaces the embedding bound even when the whole list has exponentially many distinct sums on scale $m$.

In the [independent probe comparison (4)–(9)](transferring-independent-probes-to-two-coloured-signings.md#leaving-a-slot-available) the sum $X$ with dummy slots therefore also has conditional entropy $O(K)$ by (5) there. Apply the comparison with full letters of mass at least $\alpha/(2m)$ for a small fixed $\alpha>0$. Give those letters the projected $j$-row values. For any sublist of these distinct letters used as probes, the entropy of the independent sum given $U$ and the flags is at most

~~~math
       \mathsf H(S_j(B)\mid U)+
            K\left(\kappa\theta+
                O\left(\frac b\alpha
                         \left(\frac{\delta}{\theta}+L\sqrt\kappa\right)\right)
                +o(1)\right).                                       \tag{6}
~~~

Indeed each expected number of available copies in the last step of that comparison is now $bq=b\delta K/(mp)$. The error uses $\delta\ln(1/p)=L$. There is no assumption of a uniform position law or a particular target in that comparison.

For clarity, call a direction $(1,\pm1,\pm1)$ active at a site if its mass including both orientations is at least $\alpha/m$. Write $s_i$ for their number and $a_i$ for the number of their distinct directions in the first two rows. Select a heavier orientation of an active lift for each represented two-row direction. Apply (3) independently in the two directions. For three rows take a plane through two of the four directions, use both where active, and one outside representative at each site where possible. The two outside directions agree up to sign in the quotient by the plane by the parallelogram identity. Any three are independent since the field is odd. Read the quotient first, then condition on its individual coins to charge the two in-plane directions independently. Averaging over the six planes gives three-row charge $c_s=s-\binom{s}{2}/6$ at a site of multiplicity $s$. These are precisely the two bounds in (7) of the three-signing argument, with coefficient $dK/m$ in place of the log measure and errors from (3) and (6).

Set $u=m^{-1}\sum_i((1-t)a_i+t c_{s_i})$. By the one-letter estimates (8) and (10) there,

~~~math
  \ln(k!Z)
  \le k\ln(2m)
      +\max_{0\le u\le r}
          \left[k\ln\left(\frac{2^{r-1}}r u+16\alpha\right)
                                     -dK u\right]+\mathcal E K ,
~~~

where $\mathcal E$ is bounded by the error coefficients of (3), (6) up to constant factors, plus $O(\kappa+\alpha\ln(1/\alpha))$. The two group entropies after the prefix cost at most the sum of their one-letter entropies minus the corresponding block sum entropy. Recording the prefix in full costs only $O(b')$ extra since both one-letter entropies are $\ln m+O(1)$ in expectation. At a site the effective number of directions $a_i^{1-t}s_i^t$ is at most $(2^{r-1}/r)((1-t)a_i+t c_{s_i})$, and letters of total mass at most $4\alpha$ account for the additive $16\alpha$.

Replace $u$ by $u+16\alpha r/2^{r-1}$ to remove the term in the log, paying $O_{d_0}(\alpha K)$, then maximize over all positive arguments. The maximizer is $k/(dK)$. Stirling gives (5), taking $\alpha$ sufficiently small, then $\kappa$ sufficiently small and then $\delta$ small relative to the lower bound on $\theta$. The remaining errors go to zero at these fixed parameters.

## From three signings to energy

Use the [doubled-coordinate count](the-additive-energy-of-the-rarest-successful-layer.md#counting-coordinates-equal-to-two). For a given vector of pair sums let $J$ be its $j$ doubled positions and $V$ its $k=K-2j$ single positions. The number $R_J(V)$ of ordered pairs giving these sites is at most $2^k$. Fix a maximizing $j$ for the total contribution to $E$ and pass to a subsequence on which $j/K$ converges.

If this limit is positive, the bound $\binom mj\binom m{K-2j}4^K$ gives $A\to0$, since its log is $(K-j)\ln(m/K)+O(K)$ while $2\ln\binom ml=K\ln(m/K)+O(K)$. Otherwise $k\sim K$. As in the cited count, fixing both signings on $J$ gives two prescribed targets on the disjoint parts of $V$. Their sum and difference give two signings of all of $V$ whose agreement set recovers the parts. There are at most $4^j$ choices on $J$. Thus convexity at order $a$ and Cauchy–Schwarz give

~~~math
           \sum_V R_J(V)^2
             \le 2^{k(2-a)}4^{ja}\max_y \sum_{|V|=k}T_y(V)^{2a}.
~~~

Apply (5) and sum over $J$. Since $\ln\binom mj\le j\ln(m/K)+o(K)$ when $j=o(K)$, the loss of $2j$ in $k$ absorbs this extra factor. The number $l+1$ of possible overlap sizes costs $o(K)$ in the log. We conclude

~~~math
       \frac1K\ln E
          \le\ln\frac{2m}{dK}+a\ln2-\ln a+\omega+o(1).
~~~

Subtract $K^{-1}\ln\binom ml^2=\ln(2m/K)+1+o(1)$. As $a\ln2=1$, this gives $A d\le(\ln2)e^{\omega+o(1)}$. Choose $\omega$ small enough in terms of $\epsilon$ to obtain (4), completing the proof.

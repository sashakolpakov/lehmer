# Sparse recovery by recording pairs at exceptional distances

## How many occurrences the sum determines

Let $\alpha$ be a nontorsion algebraic unit of sufficiently small log Mahler measure $H$. Put

~~~math
 L=\ln(1/H),\qquad T=H^{5/3}/L^{13/3} .
~~~

Choose $j$ positions independently and uniformly from the integers in $[0,n)$, with replacement. Let $`N_i`$ count the draws at $i$, $`Z=\sum_iN_i\alpha^i`$, and $N'$ be an independent copy of $N$ conditional on $Z$.

**Theorem.** For every fixed $C>0$, uniformly in $n$ and $1\le j\le CnT$,

~~~math
 \boxed{\begin{aligned}
    \mathsf H(N\mid Z)&\ll_C j/L^2,
    \\ \max_{i\lt n}\frac n{2j}\mathbb E(N_i-N'_i)^2&\ll_C L^{-2},
    \\ R_j=\frac1{2j}\mathbb E\|N-N'\|_1&\ll_C L^{-2}.
 \end{aligned}}                                                     \tag{1}
~~~

This increases the [previous sample size](counting-possible-replacements-of-one-sparse-digit-at-once.md#recovery-from-the-sum) by a factor $H^{-5/24}/L^{1/3}$. No positions are given to the observer. We charge the entropy of a short additional message in the proof. This lets us exclude pairs of interfering occurrences wherever they lie in the word.

We prove, for independent Poisson counts of mean $`0<t\le CT`$,

~~~math
                   \mathsf H(N\mid Z)\ll_C nt/L^2.                    \tag{2}
~~~

Entropies are in nats. The [prime version](#a-test-in-the-prime-cycle) gives a sufficient condition for exponential growth which remains open.

## Two tests from one list of coefficients

Use the [contracting projection (3)](../2026-12-22/detecting-one-sparse-digit-by-a-low-rank-projection.md#a-projection-separating-large-coefficients). There is an additive map $U$ on $\mathbb Z[\alpha]$ and a contraction $A$ on a real Hilbert space with

~~~math
 u_i=U(\alpha^i)=A^iu_0,\qquad
 \|u_0\|=1,\quad v_i=\langle u_i,u_0\rangle,\qquad
 \sum_{i\ge0}v_i^2=(1-e^{-2H})^{-1}\ll 1/H.
~~~

In particular $`v_0=1`$, $`|v_i|\le1`$. Extend $v$ by zero to negative indices. For any fixed $a>0$ let

~~~math
 E_a=\{h\ge0:v_h\ge a\},\qquad
 g_a(i)=\sum_{h\in E_a}v_{i+h}\quad(i\ge0).
~~~

Both lists $`v_i,g_a(i)`$ are observable. For a reading $`q=\sum_i n_i\alpha^i`$, applying $`\langle U(\cdot),u_0\rangle`$ to $q$ or to $`\sum_{h\in E_a}\alpha^h q`$ gives the corresponding weighted sum of the counts. The triangle inequality in $\ell^2$ gives

~~~math
               |E_a|\ll_a 1/H,\qquad \sum_i g_a(i)^2\ll_a H^{-3}.
                                                                    \tag{3}
~~~

Fix $\rho=1/128$, $b=\rho/100$, $z=b/4$. Set

~~~math
     K=\lceil H^{-2/3} L^{1/3}\rceil,\qquad B=K/(10^4L),\qquad
     D=\{d\in\mathbb Z:\sum_{h\in E_z}|v_{h+d}|>B\}
                   \ \cup\ \{0\}
~~~

and add the negatives of all its members to $D$. As in (3),

~~~math
                |D|\ll H^{-3}/B^2+1\ll H^{-5/3}L^{4/3}.                    \tag{4}
~~~

Call an index large if $`v_i\ge b`$, and near if $`v_i>1-\rho`$. For a set $F$ of nonnegative indices write $`r_F(i)=|F\cap[0,i)|`$.

**One near index.** Write $P$ for the near indices. Then

~~~math
 \begin{aligned}
      g_{1/2}(0)-g_{1/2}(i)&\ge (1/2-\rho) r_P(i),
       \\ i\in P,\quad j-i\notin D&\ \Longrightarrow\ |g_{1/2}(j)|\le B.
 \end{aligned}                                                       \tag{5}
~~~

Indeed for $`F(s)=(s-1/2)_+`$ we have $`g_{1/2}(0)=|E_{1/2}|/2+\sum_{m\ge0}F(v_m)`$, and the shifted sum is at most $`|E_{1/2}|/2+\sum_{m\ge i}F(v_m)`$. Also $i\in P$ gives $`\|u_i-u_0\|\le\sqrt{2\rho}`$, so $`|v_{i+h}-v_h|\le\sqrt{2\rho}`$ by contraction. Thus $`i+E_{1/2}\subseteq E_z`$. Apply the defining test for $D$ to $d=j-i$.

**Two large indices.** If $i,j\ge0$, $j-i\notin D$ and $m=\min(i,j)$, then

~~~math
   g_{2z}(0)-g_{2z}(i)-g_{2z}(j)
          \ge \tfrac b2 r_{E_b}(m)-(2+1/(2z))B .                     \tag{6}
~~~

To prove this put $`F(s)=(s-2z)_+`$ and $`E=E_{2z}`$. For $h\in E$, put $`s=v_{h+i}`$ and $`w=v_{h+j}`$. Then

~~~math
      s+w\le 2z+F(s)+F(w)
          +{\bf1}_{s\ge z}|w|+{\bf1}_{w\ge z}|s|.
~~~

Indeed if neither threshold is reached, the constant suffices. Otherwise keep a term reaching the threshold and charge the absolute value of the other. The two cross terms sum over $h$ to at most $2B$ by the definition of $D$.

The two $F$ sums use sites in $(i+E)\cup(j+E)$, all at least $m$. A duplicate requires two members of $E$ at distance $`|j-i|`$. There are at most $B/(2z)$ such duplicates, again by the definition of $D$. Each costs at most one. Subtracting the resulting bound from $`g_{2z}(0)=2z|E|+\sum_{l\ge0}F(v_l)`$ leaves the contribution before $m$ up to the stated errors. This proves (6).

## Recording the exceptional occurrences

Write $\eta=t/T$, so $`0<\eta\le C`$. Mark every occupied position that has another occurrence at a signed distance in $D$. Distance zero requires a second occurrence at the same position. Let $M$ be the vector of indicators of marked positions. By independence and the Poisson factorial moment,

~~~math
   \Pr(M_i=1)\le t^2 |D|\ll t\eta/L^3,\qquad
   \mathsf H(M)\ll_C nt/L^2 .                                       \tag{7}
~~~

The entropy estimate uses the sum of binary entropies and $`\eta|\ln\eta|=O_C(1)`$. We can pay (7) once for the whole word in bounding

~~~math
 \mathsf H(N\mid Z)\le \mathsf H(M)+
      \sum_{i\lt n}\mathsf H(N_i\mid M,Z,N_0,\ldots,N_{i-1}).
~~~

In each summand subtract the disclosed digits and divide by the current power. Relabel the remaining suffix from zero. Write $`Y=\sum_{i=1}^l N_i\alpha^i`$, with law $\mu$, and $`\mu_i`$ for the law translated by $\alpha^i$. We must distinguish $`N_0=0`$ from $`N_0=1`$ at $`q=N_0+Y`$. We count $`N_0\ge2`$ as an error at cost $O(t^2)$.

The decoder can use the following tests at $q$. First require that no large index in $[1,l]$ be marked. For a list $f$ equal to $v$, $`g_{1/2}`$ or $`g_{2z}`$ write $f[q]$ for its additive reading and

~~~math
      W_f=\sum_{i=1}^l f(i)(N_i-t).
~~~

Require

~~~math
 \begin{aligned}
 |v[q]-\mathbb Ev[Y]-1|&\le\rho/4,
 \\ |g_a[q]-\mathbb Eg_a[Y]-g_a(0)|&\le K\qquad(a=1/2,2z).
 \end{aligned}                                                       \tag{8}
~~~

Given $`N_0=1`$, failure of the mark test costs $O(t/H)$ since a mark requires occupancy, regardless of what happened before the suffix. The other tests cost $O(t/H+tH^{-3}/K^2)$ by Chebyshev and (3). Thus this conditional error is $`O_C(\eta/L^5)`$.

There is a separate comparison for a list $I$ of early indices. Include the first $\lceil 10K\rceil$ positive near indices and the first $\lceil 20K/b\rceil$ positive large indices, stopping at $l$. The subprobability of $Y$ on words with an occurrence in $I$ is bounded by $`t\sum_{i\in I}\mu_i`$. This follows by weighting by the count at the site and using $`k\Pr(N_i=k)=t\Pr(N_i=k-1)`$. Use the [prescribed shift bound (5)](../2026-12-22/detecting-one-sparse-digit-by-a-low-rank-projection.md#overlap-with-a-prescribed-shift) at $\alpha^i-1\ne0$. Its proof applies throughout $`0<t\le1`$. We obtain

~~~math
 \sum_q\min\left(t\mu_0(q),t\sum_{i\in I}\mu_i(q)\right)
   \ll t K(t/H)\ln(\mathrm e/t)\ll_C t\sqrt\eta/L^3 .                \tag{9}
~~~

Choose one only if the tests pass and the first mass in the minimum is at least the second. For words with $`N_0=1`$ rejected by the comparison and words with $`N_0=0`$ accepted despite an early occurrence, (9) bounds the combined error. The common Poisson factor is at most one. All these bounds are unconditional over the marks. We never assume independence after conditioning on the message.

## Controlling false positives

Suppose $`N_0=0`$, there is no early occurrence and all tests pass.

**A near occurrence at $i$.** Weight by $`N_i`$ and remove one such occurrence. This costs a factor $t$ and leaves the original independent law for the residual counts, subject to the event being bounded. By (5) and (8), the residual $`W_g`$ for $`g=g_{1/2}`$ must be at least $3K$. Since $i$ was unmarked, no residual occurrence can have $`|g(j)|>B`$. The omitted coordinates of $`W_g`$ contribute in absolute value at most

~~~math
              t\sum_{|g(j)|>B}|g(j)|\ll tH^{-3}/B=o(K)
~~~

by (3). Consequently the centered sum on $`|g(j)|\le B`$ must exceed $2K$.

At $s=3\ln(1/t)/K$ the log moment generating function of that truncated sum is at most

~~~math
       O(t s^2 e^{sB} H^{-3})=o(1).
~~~

Indeed $`e^y-1-y\le y^2e^{|y|}/2`$ and $tH^{-3}/K^2\ll\eta/L^5$. The factor $e^{sB}=t^{-3/(10^4 L)}$ is bounded by a constant times $\eta^{-3/(10^4 L)}$, which the factor $\eta$ absorbs even with the squared logarithm. The tail probability is $O(t^6)$. Summing over the $O(1/H)$ possible indices costs $O(t^7/H)$.

**No near occurrence.** Except at probability $O(t^3)$ there must be at least two large occurrences. In fact, if at most one occurs, its contribution to the centered $v$ reading on large positions is at most $1-\rho$. By (8) the centered sum on $`v_i<b`$ must exceed $\rho/2$. At $s=\ln(1/t)/(4b)$ its log moment generating function is at most

~~~math
       \frac{t}{b^2}\left(\sum_i v_i^2\right)
                     (e^{sb}-1-sb)\ll t^{3/4}/H=o(1)
~~~

by monotonicity of $(e^y-1-y)/y^2$. The asserted tail bound follows since $\rho/(8b)>3$.

Weight by the number of pairs of large occurrences and remove them. The sites $`i<j`$ are distinct and $j-i\notin D$ since both are unmarked. This costs $t^2$ per pair. For the residual law, (6) and (8) require

~~~math
                 W_{g_{2z}}\ge (b/2)r_{E_b}(i)-O_b(K).
~~~

For a fixed residual realization there are at most $`O_b(K+|W_{g_{2z}}|)`$ possible smaller indices because their ranks are distinct. There are at most $`O_b(1/H)`$ possible larger ones. Hence the probability cost for this case, apart from the stated tail, is at most

~~~math
     O_b\left(\frac{t^2}{H}\left(K+\sqrt{tH^{-3}}\right)\right)
                 \ll_C t\eta/L^4 .                                   \tag{10}
~~~

In particular this estimate uses just one expectation of the residual fluctuation, even when the number of pairs is large.

## Entropy and resampling

Combining (8)–(10) and the tail estimates, the probability of an incorrect decision on positivity is $`O_C(t\sqrt\eta/L^3)`$. Its binary entropy is $`O_C(t/L^2)`$ since $`\sqrt\eta|\ln\eta|`$ is bounded. Given positivity the excess above one has conditional mean $O(t)$. Its entropy, multiplied by the probability of positivity, is $O(t^2\ln(\mathrm e/t))$ by the geometric entropy bound. The chain rule with (7) proves (2).

Now use [the argument for every position at fixed sample size](counting-possible-replacements-of-one-sparse-digit-at-once.md#every-position-at-fixed-sample-size). The two independent Poisson layers bound the sum of the expected posterior variances by $`O_C(nt/L^2)`$ from (2). Translating the original interval inside one of length $3n$ and disclosing extra counts bounds each expected posterior variance by $`O_C(t/L^2)`$. Take $t=4j/n$ and condition further on the Poisson total. The expected conditional variance and conditional count entropy at fixed sample size are nondecreasing with that size, by disclosing the extra draws. The total is at least $j$ with probability bounded below. This gives (1) since a conditional resampling doubles the expected conditional variance in mean square, and the magnitude of an integer is at most its square.

## A test in the prime cycle

Take an $n$-bit prime $p$ and a multiplier $x$ of order at least $n$. Let

~~~math
 s=\frac1n\ln\left|\sum_{i=0}^{n-1}\{0,x^i\}\right|,
 \qquad L_s=\ln(\mathrm e/s),\qquad
 j=\min\{n,\lceil Cn s^{5/3}/L_s^{13/3}\rceil\}.
~~~

Use $`R_j`$ in (1) with the reading in the prime field. Uniform exponential growth is equivalent to the existence of fixed constants $c,C>0$ for which

~~~math
                        \boxed{R_j\ge c/L_s}                         \tag{11}
~~~

at every sufficiently large eligible input.

Indeed a uniform positive lower bound for $s$ lets us take $j=n$ and use [the entropy lower bound for resampling at that size](counting-possible-replacements-of-one-sparse-digit-at-once.md#the-test-in-the-prime-cycle). If uniform growth fails, use [the long reductions](../2026-12-22/what-one-sum-determines-at-the-matching-length.md#the-choice-of-inputs) with $H\to0$, $s\sim H$, $nH^2\to\infty$ and $d\ln(6n)=o(nH)$ for degree $d$. Since $nT\to\infty$ we have $`j\ll_C nT`$. Every collision at this sample size lifts. A nonzero algebraic difference has nonzero integral norm bounded in magnitude by $`e^{nH}(2n)^d<p`$, so cannot reduce to zero. The conditional resampling laws therefore agree. Equation (1) gives $`R_j\ll_C L_s^{-2}`$ along these inputs, contradicting (11).

The lower bound (11) is open. The two tests above give an upper bound on the resampling error on the hypothetical slow inputs.

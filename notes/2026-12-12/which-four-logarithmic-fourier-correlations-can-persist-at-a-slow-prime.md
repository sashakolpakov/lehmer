# Which four logarithmic Fourier correlations can persist at a slow prime

Fix positive $C,\kappa$. At an odd prime $p$, put $n=\lceil\log_2p\rceil$ and take $x\in\mathbb F_p^\times$ of multiplicative order at least $\kappa n$. Let $S_n(x)$ be the ordinary subset sums of $1,x,\ldots,x^{n-1}$. Define $f_p(h)=\ln|1+\exp(2\pi i h/p)|$ and use one uniform nonzero $h$ in every factor of

```math
   J_p(i_1,\ldots,i_r)=\mathbb E_{h\ne0}
                    \prod_{j=1}^r f_p(hx^{i_j}).
```

The variables are already centered, since $f_p(h)=\ln|1-e_p(2h)|-\ln|1-e_p(h)|$ for $h\ne0$, where $e_p(t)=\exp(2\pi i t/p)$. Adding the same integer to every index preserves $J_p$. The following statements hold uniformly along every sequence with $p\to\infty$ and $\ln|S_n(x)|=o(n)$. In each test the integer sites are distinct, with diameter at most $Cn$.

- Every three-site moment tends to zero.
- A four-site moment tends to zero unless its sorted indices satisfy $i_1+i_4=i_2+i_3$. At every four-site test its distance from the closed set

  ```math
       \mathcal V=\{0\}\cup
          \left\{\frac{\zeta(4)}{8m^2}:m\in\mathbb Z,\ m\ge2\right\}
  ```

  tends to zero.
- For $1\le a<b<c$ with $a+c\le Cn$,

  ```math
   \min\{|J_p(0,a,b,a+b)|,\ |J_p(0,a,c,a+c)|\}\longrightarrow0 .
  ```

Consequently a defect of any fixed size $\delta>0$ in any one of these tests implies $|S_n(x)|\ge\exp(c_{C,\kappa,\delta}n)$ at every sufficiently large eligible prime. For the last test the defect is a lower bound $\delta$ for both moments in absolute value. In particular one fixed negative four-site moment, or two individually allowed positive moments on rectangles sharing their shorter side, can certify exponential growth even when the pair covariance matrix is close to diagonal. Failure of a uniform positive exponent would supply a sequence with $\ln|S_n(x)|/n\to0$ exhibiting the same fixed defect. [The pair covariance criterion](when-logarithmic-fourier-correlations-force-growth-at-the-original-multiplier.md)

## Truncating the logarithms uniformly

For $1\le Y\le(p-1)/2$ write

```math
  f_Y(h)=\sum_{j=1}^Y \frac{(-1)^{j-1}}{j}\cos(2\pi jh/p).
```

On the full field with normalized counting measure, $`\|f_p-f_Y\|_2\ll Y^{-1/2}`$. Indeed the discrete coefficient of $\cos(2\pi jh/p)$ in $f_p$ differs from $(-1)^{j-1}/j$ by $O(1/p)$ for $j\le(p-1)/2$. This follows by Abel summation of the two alternating tails at indices congruent to $\pm j$ modulo the odd prime. The constant term is $(\ln2)/p$. Parseval gives the stated estimate. Moreover $`\|f_p\|_q+\|f_Y\|_q\ll_q1`$ for every fixed $2\le q<\infty$. The complex Fourier coefficients have uniformly bounded $\ell^{q/(q-1)}$ norm by the same estimates, so finite-group Hausdorff–Young applies. [Discrete coefficients and Parseval estimate](when-logarithmic-fourier-correlations-force-growth-at-the-original-multiplier.md#resolving-a-covariance-into-one-rational-number)

Use $q=2(r-1)$ in the telescoping difference of two products of $r$ factors. Hölder bounds each term by one $L^2$ truncation error times $r-1$ bounded $L^q$ norms. Dilating each function preserves those norms. The change from the nonzero-field mean of the exact product to its full-field mean costs $O_r(1/p)$, by the bounded product mean and $f_p(0)=\ln2$. Consequently $J_p$ differs from the full-field mean of the truncated product by $O_r(Y^{-1/2}+1/p)$, uniformly in the sites, the mark and the prime. Orthogonality gives that truncated mean as

```math
 \sum_{\substack{1\le |v_j|\le Y\\ \sum_j v_j x^{i_j}=0\bmod p}}
                    \prod_{j=1}^r\frac{(-1)^{|v_j|-1}}{2|v_j|}.       \tag{1}
```

## Bounded harmonics at a common algebraic unit

On a slow sequence let $E$ be minus the natural logarithm of the largest atom of the ordinary $n$-bit endpoint. Then $E\le\ln|S_n(x)|=o(n)$. The observed-atom lifting theorem at $n=\lceil(\ln p)/(\ln2)\rceil$ supplies a marked algebraic unit $\alpha$ whose reduction is $x$, with degree $d=O(E/\ln(2+n/E))=o(n)$ and $H=\ln M(\alpha)=O(E/n)=o(1)$. Its cyclotomic alternative would imply $E\gg\min(n,\mathrm{ord}_p(x))\gg_\kappa n$. Thus the unit is nontorsion. Smyth's theorem makes it reciprocal eventually. [Observed-atom lift and its cyclotomic alternative](../../solved-conjectures/research/lehmer-mahler-measure/binary-growth-from-the-order-or-a-moving-rational-return.md#lifting-with-the-observed-atom) · [Smyth's nonreciprocal measure theorem](https://doi.org/10.1112/blms/3.2.169)

Normalize the first exponent to zero. For fixed $Y$, each modular relation in (1) holds at this same $\alpha$, simultaneously for all lists of diameter at most $Cn$. Indeed a nonzero native value would have a nonzero integral norm divisible by $p$ and of log magnitude at most $d\ln(rY)+CnH=o(\ln p)$. Conversely every native relation reduces. This transfers bounded tests on any number of lists without an exceptional set of primes. [Norm bound at the marked factor](../../solved-conjectures/research/lehmer-mahler-measure/binary-growth-from-the-order-or-a-moving-rational-return.md#separating-a-power-return)

No two distinct powers of a nontorsion unit are rationally dependent. For three distinct powers a rational relation at a reciprocal nontorsion unit would give $M(\alpha)\ge(3+\sqrt5)/2$. For instance write $A+B\alpha^u=-D\alpha^v$ with nonzero rational coefficients. Multiply by its inverse-embedding equation to see that $\alpha^u+\alpha^{-u}$ is a rational algebraic integer. Nontorsion makes its absolute value at least three. The real quadratic field of $\alpha^u$ contains the nontorsion relative norm of $\alpha$ from $\mathbb Q(\alpha)$. This norm has rational norm one since $\alpha$ is reciprocal. Its measure is therefore at least $(3+\sqrt5)/2$, and taking products of conjugates in the norm gives $M(\alpha)$ at least as large. Thus the triple sum (1) is empty eventually. Any two independent rational relations on four powers would eliminate one site to give a relation on three or fewer. The rational relation space on four sites has dimension at most one. [Reciprocal trinomial factor bound](../../solved-conjectures/research/lehmer-mahler-measure/coefficient-independent-end-gaps-for-factors-of-sparse-polynomials.md#trinomials-and-two-successive-constraints-for-quadrinomials)

For each fixed $Y$, an integer four-term host with coefficients bounded by $Y$ and not reciprocal up to sign has a uniform factor gap at reciprocal nontorsion units. The primitive-width theorem bounds its span after dividing out the common exponent divisor $g$, in terms of $Y$ alone. Thus $\alpha^g$ lies in bounded degree. The relative norm of $\alpha$ to $\mathbb Q(\alpha^g)$ is nontorsion, since its $`g`$th power is a positive power of $\alpha^g$. Its Mahler measure is at most $M(\alpha)$ by grouping conjugates. Northcott finiteness and Kronecker's theorem give the positive bounded-degree gap. Hence in (1) all surviving four-term hosts are reciprocal or antireciprocal once the prime on the slow sequence is sufficiently large for this $Y$. [Primitive-width theorem and the power descent](../../solved-conjectures/research/lehmer-mahler-measure/a-degree-bound-in-the-coefficient-height-for-reciprocal-factors-of-quadrinomials.md#consequences-for-mahler-measure)

## The value contributed by one rational relation

A reciprocal or antireciprocal host on four distinct sites requires symmetric support. Normalize the sites to $0,a,b,a+b$ with $0<a<b$. If (1) is nonempty, all its coefficient vectors are integral multiples of a primitive vector

```math
                 (A,B,\epsilon B,\epsilon A),\qquad
            \epsilon\in\{-1,1\},\qquad \gcd(A,B)=1 .
```

Both coefficients are nonzero. Equal magnitudes would factor the host into two rational binomials with only torsion roots. Write $M_0=\max(|A|,|B|)$ and $m=|AB|\ge2$. Every multiple has even total absolute coefficient sum, so each contributes positively in (1). The two choices of overall sign give the truncated value

```math
                \frac1{8m^2}\sum_{j\le Y/M_0}\frac1{j^4}.
```

Since $M_0\le Y$ and $m\ge M_0$, its distance to $\zeta(4)/(8m^2)$ is $O((M_0/Y)^3/m^2)=O(Y^{-2})$. An empty sum gives zero. The bounds hold uniformly for large primes at each fixed cutoff, and the truncation error tends to zero as $Y\to\infty$. This proves the one-list assertions. The set $\mathcal V$ consists of possible values allowed by this argument. Whether a positive value occurs along a slow sequence remains open.

The Fourier constant can be checked at a fixed unit. The polynomial $Z^4-2Z^3-2Z+1$ is irreducible. Substituting $t=Z+Z^{-1}$ gives $t^2-2t-2=0$, and the conjugate $1-\sqrt3$ lies in $(-2,2)$, so $t^2-4$ is not a square in $\mathbb Q(t)$. At a root the only rational relation on the sites $0,1,3,4$ is therefore $(1,-2,-2,1)$ up to scale. At its reducing primes the moment tends to $\zeta(4)/32$. For every fixed $Y$ the nonzero native norms for this fixed four-site test have only finitely many prime divisors, so the same truncation argument applies. For a finite check, $p=126223907$, $x=140$ and $Y=12$ give exactly twelve terms in (1). Pairing the residues $v_1+140v_2$ with $-140^3v_3-140^4v_4$ over all $1\le |v_j|\le12$ leaves exactly the multiples with $1\le|j|\le6$. Their total is $14011361/414720000$.

## Two tests with the same shorter side

Suppose on a slow sequence that both rectangle moments in the third assertion have absolute value at least $\delta$. Choose one fixed $Y$ large enough that the truncation error is less than $\delta/2$ at all large primes. Both sums (1) are then nonempty. After a subsequence their primitive coefficients and signs are fixed. Each test gives an equation of the form

```math
      \alpha^b=\pm\frac{A+B\alpha^a}{B+A\alpha^a}
```

at the common unit, with possibly different coefficients for the test at $c$. For both hosts $a$ is the end gap. The sparse end-gap estimate applied to their four nonzero coefficients gives $a/(a+b)=O(H^2)$ and $a/(a+c)=O(H^2)$ as $H\to0$. Thus both ratios $b/a$ and $c/a$ tend to infinity. [End gaps with rational coefficients](../../solved-conjectures/research/lehmer-mahler-measure/coefficient-independent-end-gaps-for-factors-of-sparse-polynomials.md)

Choose an expanding embedding $\sigma$ and put $z=(\sigma\alpha)^a$, $R=|z|>1$. At the first test,

```math
   R^{2b/a}=1+\frac{(B^2-A^2)(R^2-1)}{|B+Az|^2}.
```

Thus $|B|>|A|$. For fixed $A,B$ there is an $\eta>0$ such that $|B+Az|\ge(|B|-|A|)/2$ for $1<R\le1+\eta$. The identity then bounds $(b/a)\ln R$ by $O_{A,B}(\ln R)$ there, since $R^2-1=O_\eta(\ln R)$. This excludes the whole interval eventually. For $R>1+\eta$ the equation gives

```math
       |z+B/A|\le (1+|B/A|R)R^{-b/a}
                 \le (1+|B/A|)(1+\eta)^{1-b/a}.
```

Therefore $z$ approaches the rational pole $-B/A$. Applying the same argument to the second test at the same embedding forces its pole to be identical. The ratio $B/A$ determines the rational function $(A+BZ)/(B+AZ)$ uniquely. Dividing the two equations gives $\alpha^{b-c}=\pm1$, impossible for the distinct integers $b,c$ at a nontorsion unit. This proves the two-test assertion. These growth implications use unconditional bounds. A uniform exponential lower bound on all eligible marks remains open.

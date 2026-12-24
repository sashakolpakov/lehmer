# A uniform error for the number of exceptions in one coset

## The finite bound

Use the [coset count and its limit](the-largest-number-of-exceptions-in-a-multiplicative-coset.md#a-limit-in-prime-cycles). At bit length $n$ put $R=\lceil e^{\sqrt n}\rceil$ and let $`N_n(\tau)`$ be the largest number of exceptions in one multiplicative coset of order at most $\sqrt n$, over all $n$-bit primes. We consider only multipliers of order at least $n$. The two tests are

~~~math
 \begin{aligned}
     E(x)&=\sum_{i=1}^n\{0,\ldots,R\}(x^i-x^{-i}),
     \\ D(x)&=-\ln\left(\min_{0\ne z\in E(x)-E(x)}\frac{|z|_p}{p}\right)
                                                   \le\tau n,\qquad
     \text{or}\qquad\ln|E(x)|\le\tau n .
 \end{aligned}
~~~

The latter counts at least as many exceptions. Write $C(\tau)$ for the common limit of $`N_n(\tau)/\sqrt n`$. We take all primes here.

**Theorem.** With an absolute implied constant, under either test,

~~~math
  \boxed{\displaystyle
     \sup_{0\le\tau\le0.17}
        |N_n(\tau)-\sqrt n\,C(\tau)|\ll(\ln n)^7.}                    \tag{1}
~~~

The upper bound on $`N_n`$ already has error $O(\ln n)$ by [finite domination (4)](the-largest-number-of-exceptions-in-a-multiplicative-coset.md#all-the-exceptions-in-one-coset-lift-together). We prove the lower bound for the stronger test. The issue is uniformity when the algebraic units attaining the limit change with $n$. In particular, powers of a variable odd integer will replace powers of a prime.

## Counting all the small orbits

For $C(\tau)>0$ use a family $F$ attaining the [algebraic maximum (2)](the-largest-number-of-exceptions-in-a-multiplicative-coset.md#a-limit-in-prime-cycles) after [removing a common radical](the-largest-number-of-exceptions-in-a-multiplicative-coset.md#removing-a-common-radical). In this paragraph and below $m$ denotes the common exponent **after** removal. Put

~~~math
   J=|F|,\qquad D=\max_{z\in F}\deg z,\qquad H=\max_{z\in F}\ln M(z).
~~~

All $z$ have the same absolute logarithmic height, so the two maxima are simultaneous. Thus

~~~math
              C(\tau)=J\min\{1/m,\ 2(\tau-H)/D\}.                    \tag{2}
~~~

For $`z_0\in F`$ write $`K=\mathbb Q(z_0^m)`$, $k=[K:\mathbb Q]$ and $`L=K(\mu_m)`$. The units of $F$ belong to $L$. To check this assertion after compression, one may first have a larger cyclotomic group $`\mu_{m_0}`$, with $`m\mid m_0`$. In that case repeat compression as long as the radical degree at the current exponent exceeds one. Each step strictly decreases the exponent and cannot decrease the score. This ends with $F\subset L$.

Write $`s=[L:\mathbb Q(\mu_m)]`$, $b=k/s$ and $A=D/k$. For a member $z$ of degree $D$, $`\mathbb Q(\mu_m,z)=L`$. Thus $[\mathbb Q^{\rm ab}(z):\mathbb Q^{\rm ab}]\le s$ and the largest abelian subfield of $\mathbb Q(z)$ has degree at least $D/s=bA$. The [abelian subfield estimate (1)](../2026-12-19/abelian-subfields-and-the-relations-at-all-later-powers.md#the-height-estimate) gives

~~~math
          bA\ll\left(\frac{\ln(2D)}{\ln\ln(5D)}\right)^3             \tag{3}
~~~

since $H\le0.17$.

Here is an elementary count that includes all orbit sizes up to $A$. Identify $`z_0\mu_m`$ with $\mathbb Z/m$ by fixing a primitive root. The group $`\mathop{\mathrm{Gal}}(L/K)`$ identifies with a subgroup $U$ of index $b$ in $(\mathbb Z/m)^\times$. On these labels its action is $`a\mapsto u a+c_u`$. It is abelian, so

~~~math
           (u-1)c_v=(v-1)c_u\pmod m .
~~~

Put $`g=\gcd(m,\{u-1:u\in U\})`$. Taking a Bézout combination in $v$ gives a fixed $\lambda$ modulo $m$ with $`g c_u=(u-1)\lambda`$ for all $u$. Consequently $a\mapsto ga+\lambda$ carries this action to ordinary multiplication by $U$.

Every label in $F$ has orbit of size at most $A$, since $K\subseteq\mathbb Q(z)$. If $ga+\lambda$ has additive order $q$, its stabilizer in $U$ acts trivially modulo both $q$ and $g$. Hence

~~~math
                 \varphi(\mathop{\rm lcm}(q,g))\le b A .
~~~

Here we used surjectivity of reduction of the full unit group to the units modulo any divisor of $m$, by the Chinese remainder theorem. Write $\mathop{\rm lcm}(q,g)=g h$. Then $\varphi(h)\le bA/\varphi(g)$ and at most $g^2h$ labels solve $g h(ga+\lambda)=0\bmod m$.

For $Y\ge1$ one has $`\sum_{\varphi(h)\le Y} h\ll Y^2`$. Indeed, expanding the multiplicative majorant by squarefree divisors gives

~~~math
  \sum_{h\le X}\left(\frac h{\varphi(h)}\right)^3
       \le X\prod_{p\ {\rm prime}}
        \left(1+\frac{(1-1/p)^{-3}-1}{p}\right)\ll X .
~~~

On $`2^jY<h\le2^{j+1}Y`$ with $\varphi(h)\le Y$ there are therefore $O(2^{-2j}Y)$ terms. Sum the resulting geometric series and treat $h\le Y$ directly. It follows that

~~~math
       J\ll(bA)^2 (g/\varphi(g))^2
          \ll (bA)^2(1+\ln(2b))^2
          \ll \frac{(\ln(2D))^6}{(\ln\ln(5D))^4}.                    \tag{4}
~~~

For the second estimate use $\varphi(g)\le b$, $g\le 2b^2$ and $`g/\varphi(g)\le\zeta(2)\sum_{j\mid g}1/j`$. The last estimate uses (3).

## Odd radicals over a moving field

Take an odd integer $r\ge3$ and put

~~~math
  K_0=\mathbb Q(\mu_{2m},\sqrt{z_0}),\qquad
  E=K_0(\mu_{2mr}),\qquad
  F_1=E\big((\sqrt{z_0})^{1/r}\big).
~~~

Thus $`K_0`$ contains $L$. Suppose $mr\le\sqrt n$ and $D\ln n=o(\sqrt n)$. With $X=2^n$ the number of distinct rational primes in $(X/2,X)$ admitting a degree-one prime in $`F_1`$ is at least

~~~math
                       X\exp(-O(Dm\ln n)).                            \tag{5}
~~~

We give the changes to the [prime-degree argument](a-smaller-conductor-for-the-prime-coset-count.md#two-conductor-bounds). Write $`b_0=[K_0:\mathbb Q]\le4Dm`$, $`a=[E:\mathbb Q]\le r b_0`$. We have $`\ln|\Delta_{K_0}|\ll b_0\ln n`$. Indeed $`\sqrt{z_0}`$ has degree at most $2D$ and log measure at most $H$, giving the log discriminant bound $`O(\deg(\sqrt{z_0})\ln(2D))`$ by Hadamard. Adjoining a root of unity of relative degree $v$ costs at most $v\ln v$ per embedding by the relative power basis. Use the tower formula.

The Frobenius norm formula gives finite conductors for $`E/K_0`$ dividing $`2mr\mathcal O_{K_0}`$, exactly as for the prime modulus. The conductor-discriminant formula gives $`\ln|\Delta_E|\ll r b_0\ln n`$. Write $`s_1=[F_1:E]\mid r`$. This is an odd cyclic extension. For $`y=(\sqrt{z_0})^{1/r}`$ its conjugates over $E$ are $`y\mu_{s_1}`$, so $`y^{s_1}`$ is a unit of $E$. Hence the relative discriminant divides $`(s_1^{s_1})`$. For any character $\chi$ the log norm of its finite conductor is at most twice the mean over the character group. Indeed for every $\psi$ the conductor of $\chi$ divides the product of those of $\chi\psi$ and $\psi$, by the local conductor definition. Average and use the conductor-discriminant formula to get

~~~math
             \ln \mathrm N\mathfrak f_\chi\le 2a\ln s_1 .
~~~

In the [Thorner–Zaman parameters](https://arxiv.org/pdf/1803.02823#page=3) this gives

~~~math
  \ln\mathcal Q(E/K_0)\ll b_0\ln n,\qquad
  \ln\mathcal Q(F_1/E)\ll r b_0\ln n
                       \ll D\sqrt n\ln n=o(n).
~~~

The relative errors of their Theorem 1.4 tend uniformly to zero at $X,X/2$. Since $`s_1`$ is odd, a possible exceptional zero belongs to $`\zeta_E`$. Applying their [Theorems 3.1 and 3.3](https://arxiv.org/pdf/1803.02823#page=11) to $`E/K_0`$ bounds its distance from one below by $`\exp(-O(b_0\ln n))`$. Now the [dyadic difference argument](a-smaller-conductor-for-the-prime-coset-count.md#the-possible-exceptional-zero) gives (5) after removing at most $a\sqrt X$ prime ideals of residue degree above one and dividing by $a$. All estimates needed for (5) hold uniformly in the range used below.

## Fitting the number of roots to a given length

It remains to treat $C(\tau)\sqrt n>(\ln n)^7$. Then

~~~math
      D\le 2\tau J\sqrt n/(\ln n)^7,\qquad
      m\le J\sqrt n/(\ln n)^7,\qquad
      t_*:=C(\tau)\sqrt n/J\le\sqrt n/m .
~~~

By (4) this implies $D\le n$ eventually, since $J\ll\sqrt D$. Using (4) once more gives $J=o((\ln n)^6)$ uniformly, by separating bounded $D$ and using eventual monotonicity of its upper bound. Thus $D\ln n=o(\sqrt n)$ and $`t_*/\ln n\to\infty`$. Choose the largest odd integer $`r\le t_*-A_0\ln n`$, for a sufficiently large absolute $`A_0`$. Then $r\ge3$ eventually.

At a degree-one prime as in (5), the $2mr$ roots of $`Z^{2mr}=z_0^m`$ all reduce to distinct residues. Their squares form a coset of order $mr$ containing all $rJ$ distinct reductions of the $r$-th roots of the members of $F$. We may require the common $mr$-th power to have order at least $n$, by omitting prime divisors of the norm from $`K_0`$ of $`\prod_{i=1}^n(z_0^{mi}-1)`$. The log norm is polynomially bounded in $n$ by $`b_0(n\ln2+m n(n+1) h(z_0)/2)`$, with $h$ denoting absolute logarithmic height. These omissions are negligible in (5).

For any $y$ with $y^r=z\in F$, its degree is at most $rD$ and its log measure at most $H$, since $h(y)=h(z)/r$. It is reciprocal by the [disc estimate for log measures up to 0.17](inverse-moments-of-the-ordered-coset-exceptions.md#why-the-singular-weights-are-allowed). This includes reducible substitutions. By [packing in the space negated by reversal](a-degree-cutoff-from-one-missing-short-sum.md#recovering-the-minimum-with-a-degree-penalty), the values

~~~math
            v=\sum_{i=1}^n h_i(y^i-y^{-i}),\qquad |h_i|\le R
~~~

have log count bounded by

~~~math
       nH+\tfrac12 rD\sqrt n+O(rD\ln n)
          \le n\tau-\left(\tfrac12 A_0-O(1)\right)D\sqrt n\ln n .     \tag{6}
~~~

Here the constant is absolute and we used (2), $r\le\sqrt n$ and the definition of $`t_*`$. Reversal negates each value, which therefore differs from every nonzero integer. For each nonzero integer $a$ of modulus at most $X e^{-\tau n}$ the norm of $v-a$ has log absolute value $O(nrD)$ by bounding each embedding. Remove primes dividing any of these norms. Summing over $rJ\le rm\le\sqrt n$ choices of $y$, all $v$ and all such $a$, the cost is at most

~~~math
         X\exp\left(-\left(\tfrac12 A_0-O(1)\right)
                                           D\sqrt n\ln n\right).
~~~

Since $m\le\sqrt n$, (5) leaves primes for large enough $`A_0`$. The $rJ$ selected residues at any remaining prime are all exceptional. Thus

~~~math
          N_n(\tau)\ge rJ\ge\sqrt n\, C(\tau)-O(J\ln n),
~~~

which proves (1). The construction needed neither a prime in a short interval of radical degrees nor a constant depending on a fixed winner.

## One integer at each index

Here is a consequence for the [bounded moment recurrence (4)](inverse-moments-of-the-ordered-coset-exceptions.md#a-recurrence-on-bounded-powers-with-exponentially-small-error). Use the count defined by $`\ln|E(x)|`$ so the only readings needed are cardinalities. For $j\ge1$ put $M=2^j$, $n=M^2$ and $T=17/100$. Form one integer

~~~math
    A_j=\left\lfloor M^{-j-1}
               \sum_{i=1}^M(M-i)^j N_{M^2}(Ti/M)\right\rfloor .
~~~

All comparisons are finite. For example at the $i$-th threshold compare the integer cardinality with $\exp(17iM/100)$, which is not an integer. The same applies to the digit ceiling. Rational bounds from the exponential series determine each rounding by refinement.

Let $`b_j=\int_0^T (1-\tau/T)^j C(\tau)\,d\tau/T`$. Then

~~~math
                    |A_j-2^j b_j|\ll j^7 .                            \tag{7}
~~~

Indeed (1) costs $O(j^7)$ in the weighted average. The function $(1-t)^j C(Tt)$ has total variation at most two on $[0,1]$ as a product of two monotone factors in $[0,1]$. Thus replacing its integral by the grid average costs at most two after multiplying by $M$. Finally rounding costs at most one.

For **every** fixed nonzero list of polynomials $`P_0,\ldots,P_l`$ with real coefficients, failure of uniform exponential binary growth would force

~~~math
       \boxed{\displaystyle
          \limsup_{j\to\infty}
                \left|\sum_{i=0}^l P_i(j)A_{j+i}\right|^{1/j}=2 .}     \tag{8}
~~~

In fact (7) divides the expression by $2^j$ at the cost of an exponentially small error, with $`P_i`$ replaced by $`2^iP_i`$ on the bounded moments. A strict saving in (8) for even one list would give the recurrence with exponentially small error. Conversely, under uniform exponential growth the bounded moments decay exponentially, so every list gives a strict saving. The equalities use the integer counts directly. A proof of a strict saving remains open.

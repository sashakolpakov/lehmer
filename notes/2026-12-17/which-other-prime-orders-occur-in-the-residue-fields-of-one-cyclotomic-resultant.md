# Which other prime orders occur in the residue fields of one cyclotomic resultant

Let $`P`$ be the minimal polynomial of a nontorsion algebraic unit, $`d=\deg P`$, $`H=\ln M(P)`$, and $`C_q=|\mathrm{Res}(P,\Phi_q)|`$ for any integer $`q\ge2`$. If $`\ell\mid C_q`$ is prime and $`\ell\nmid q`$, then $`P\bmod\ell`$ has a root of exact order $`q`$. Its residue field has size $`a=\ell^{f}`$ with $`f=\mathrm{ord}_q(\ell)`$. Count the *other* prime orders available in extensions of these fields. The polynomial $`P`$ need only have the root of order $`q`$. The other roots of unity can be anywhere in the extensions.

Choose any nonempty finite set $`J_q`$ of positive integers and write $`b_q=\sum_{e\in J_q}\varphi(e)`$. For each prime $`s`$ to be counted at $`q`$, require a prime $`\ell\mid C_q`$ with $`\ell\nmid qs`$ such that

~~~math
                 \mathrm{ord}_s\bigl(\ell^{\mathrm{ord}_q(\ell)}\bigr)
                         \in J_q.                                       \tag{1}
~~~

Count each $`s`$ at most once at $`q`$. Different $`s`$ may use different primes $`\ell`$. If $`J_q=\{1,\ldots,E\}`$, (1) says that some extension of relative degree at most $`E`$ of one of the indicated residue fields contains a primitive $`s`$th root. The theorem permits any growth of $`E`$.

**Single-order test.** Take prime $`q`$ along any sequence with $`q/d\to\infty`$ and $`q\to\infty`$. Test the primes $`s\le b_q(q-1)`$. If a lower limiting fraction $`\delta>0`$ pass (1), then $`\liminf H\ge\delta`$. Thus a passing fraction of at least $`1/6`$ in the limit already places the lower limiting measure at least at $`e^{1/6}>1.17628\ldots`$, above the degree-ten benchmark. Only one native order is used for each polynomial, and the auxiliary primes need never recur at different native orders.

## A finite inequality uniform in the extension degrees

For any finite set $`S_q`$ of primes satisfying (1), one has

~~~math
 \frac{1}{b_q}\sum_{s\in S_q}\ln s
 \le \left(1+\frac{4}{(q+1)\ln(q+1)}\right)\ln C_q .                  \tag{2}
~~~

Assign each $`s`$ to one witnessing $`\ell`$. At this pair put $`a=\ell^{\mathrm{ord}_q(\ell)}\ge q+1`$. Every assigned $`s`$ divides $`\prod_{e\in J_q}\Phi_e(a)`$ since $`s\mid\Phi_{\mathrm{ord}_s(a)}(a)`$. The assigned primes are distinct. For each $`e\ge1`$, the cyclotomic product formula gives

~~~math
 |\ln\Phi_e(a)-\varphi(e)\ln a|
 \le\sum_{j\ge1}-\ln(1-a^{-j})
 \le 2\sum_{j\ge1}a^{-j}
 \le 4/a.
~~~

Summing uses $`|J_q|\le b_q`$. The norm of $`P(\zeta_q)`$, for $`\zeta_q`$ primitive, is $`C_q`$ in absolute value. Every prime ideal above $`\ell`$ in the cyclotomic field has residue degree $`f=\mathrm{ord}_q(\ell)`$, so $`f\le v_\ell(C_q)`$ for each witnessing $`\ell`$. Adding $`\ln a`$ across these primes costs at most $`\ln C_q`$. This proves (2). Alternatively the degree of the common factor of $`P`$ and $`\Phi_q`$ modulo $`\ell`$ is at least $`f`$ and gives the same determinant divisibility. [Residue degrees and the finite norm bound](ordinary-subset-growth-from-primes-shared-by-cyclotomic-resultants.md#the-finite-incidence-bound)

At a prime $`q`$, factoring $`X^q-1=(X-1)\Phi_q(X)`$ gives $`\ln C_q\le qH+d\ln2`$ since $`|P(1)|\ge1`$. Divide (2) by $`q-1`$. With $`X=b_q(q-1)\to\infty`$, any set containing at least $`(\delta-o(1))\pi(X)`$ of the primes up to $`X`$ has log weight at least $`(\delta-o(1))X`$. This follows by taking the smallest such primes and applying the prime number theorem. The error $`d\ln2/(q-1)`$ tends to zero. This proves the single-order test uniformly in the menu of extension degrees.

## Combining shorter orders

Fix a ceiling $`H\le B`$. Let $`Q`$ be a finite family of distinct orders in $`[L,T]`$ with $`L\to\infty`$, and set $`N=\sum_{q\in Q}\varphi(q)`$. Both the orders and the menus $`J_q`$ may depend on $`P`$. Uniformly in the choices,

~~~math
 \frac1N\sum_{q\in Q}\frac1{b_q}\sum_{s\in S_q}\ln s
 \le \left(1+\frac{4}{(L+1)\ln(L+1)}\right)
       \left(H+O_B\!\left(\sqrt{d/N}\ln(3d(T+1))\right)\right).        \tag{3}
~~~

Indeed the one-sided subset discrepancy gives $`\sum_{q\in Q}\ln C_q\le NH+O_B(\sqrt{dN}\ln(3d(T+1)))`$ for **every** set, including the archimedean exceptional orders. Sum (2) and apply this upper bound. [Uniform upper discrepancy, equation (4)](../../research/lehmer-mahler-measure/the-median-cyclotomic-resultant-at-the-degree-of-the-input.md#a-bound-uniform-over-subsets-of-orders)

For example choose $`Q`$ to be all integers in $`[T,2T]`$ with $`T=\sqrt d\,\ln^2(3d)`$. Then $`N\asymp T^2`$ by the summatory totient estimate, and the analytic error in (3) is $`O_B(1/\ln d)`$. For each $`q`$ test the primes through $`X_q=b_q\varphi(q)`$ and write $`\delta_q`$ for their passing fraction. Their log weight is at least $`(\delta_q-o(1))X_q`$ uniformly, including small $`\delta_q`$. Indeed the sum of $`\ln X_q-\ln s`$ over all primes $`s\le X_q`$ is $`o(X_q)`$ by the prime number theorem, and $`\min_{q\in Q}X_q\to\infty`$. Thus

~~~math
             \liminf H\ge
            \liminf \frac{\sum_{q\in Q}\varphi(q)\delta_q}{N}.          \tag{4}
~~~

In this example every native order is $`o(d)`$. Shared prime divisors between the integers $`C_q`$ are unrestricted.

## Transfer to the original binary sums

Let $`n=\lceil\log_2p\rceil`$ at a prime $`p`$ and suppose $`x\in\mathbb F_p^\times`$ has order at least $`n`$. Write $`Y_j(x)`$ for the number of distinct subset sums of $`1,x,\ldots,x^{j-1}`$. Along inputs with $`j\to\infty`$, $`j^2=o(n)`$ and $`Y_j(x)\le e^{j/4}`$, the short-collision theorem identifies $`P`$ from the marked multiplier. It gives $`(\ln Y_n(x))/n\ge I(H)`$, where $`I(h)=v\,\mathrm{arctanh}(v)-h`$ and $`v=\sqrt{1-e^{-2h}}`$. Consequently either test giving $`\liminf H\ge\delta>0`$ gives $`\liminf (\ln Y_n(x))/n\ge I(\delta)>0`$. The prime supports in (1) can be read from $`P`$, or from the original cyclic digit boxes when the orders fit their certified range. A positive passing fraction on unrestricted inputs remains open. [Finite cyclic construction, ranges and transfer](reading-the-local-modular-forms-from-membership-in-prime-field-digit-boxes.md)

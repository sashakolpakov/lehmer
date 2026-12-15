# A modular form for parity kernels of ordinary power blocks

Let $`P`$ be a monic integer unit polynomial of degree $`d`$. Write $`V=\mathbb F_2[X]/(\bar P)`$ and let $`s(u)`$ denote the nullity of multiplication by $`X^u-1`$ on $`V`$. Equivalently $`s(u)=\deg\gcd(\bar P,X^u-1)`$, including repeated factors. This counts the powers fixed by a stride in the sense that exactly $`2^{s(u)}`$ of the $`2^d`$ parity vectors are fixed. The parity of the benchmark Graeffe score tests whether this kernel is trivial. Recording its dimension gives a modular form of weight $`12d`$ and a sharp square-root bound on its mean. [The benchmark of level 31](a-level-31-modular-unit-for-the-first-graeffe-drop.md)

The same nullities control ordinary binary words with two pairs of equally filled blocks. If one pair has separation $`u`$, a second separation $`t`$ contributes $`s(u)-s(\gcd(u,t))`$ independent parity bits to the number of actual endpoints. For all but $`O((d^2/\log d)^{1/3})`$ of the primes $`d\le t\le 2d`$, the loss is at most one bit simultaneously for every $`u`$. This statement persists in $`C_p`$ at every sufficiently large prime with a marked root, for each fixed choice of the blocks.

## An exact modular form and its mean

There are integers $`0\le w_k\le\varphi(k)`$ such that

~~~math
 s(u)=\sum_{k\mid u}w_k,\qquad \sum_{k\ge1} w_k=d.
~~~

Indeed for an irreducible factor of $`\bar P`$ of degree $`e`$, multiplicity $`a`$ and root order $`r`$, add $`e`$ to $`w_r`$ and, for $`j\ge1`$, add $`e(\min(a,2^j)-\min(a,2^{j-1}))`$ to $`w_{2^j r}`$. Root orders are odd, so the gcd contribution at $`u`$ is $`e\min(a,2^{v_2(u)})`$ when $`r\mid u`$. The sum of the degrees of different factors of order $`r`$ is at most $`\varphi(r)`$, the number of primitive $`r`$th roots in characteristic two. At $`2^j r`$ the maximum increment per root is $`2^{j-1}`$, giving the same totient cap for every $`k`$. The weights telescope to the original degree. [Parity kernels at a fixed prime, including multiplicities](a-fixed-prime-period-test-and-its-simultaneous-escape.md#the-finite-generating-function-and-its-blind-spots)

For $`q=e^{2\pi iz}`$ let $`\Delta(z)=q\prod_{n\ge1}(1-q^n)^{24}`$. The identity

~~~math
 F_P(z)=q^{\sum_k k w_k}\prod_{u\ge1}(1-q^u)^{24s(u)}
       =\prod_k\Delta(kz)^{w_k}
~~~

makes $`F_P`$ a holomorphic modular form of weight $`12d`$ on $`\Gamma_0(\mathop{\mathrm{lcm}}\{k:w_k>0\})`$. The weight and the exponents are positive. In particular, when $`P`$ is the degree-ten benchmark this construction gives $`\Delta(31z)^{10}`$, whereas the indicator of a trivial kernel gives the level-31 ratio. Inversion of $`\Delta`$ shows that its exponential decay at the cusp zero recovers the mean nullity,

~~~math
 \lim_{y\downarrow0}-\frac{y}{2\pi}\log F_P(iy)
 =\sum_k \frac{w_k}{k}
 =\lim_{N\to\infty}\frac1N\sum_{u=1}^N s(u).
~~~

For an interval of $`T`$ consecutive positive integers the average is at most $`\sum_k w_k/k+d/T`$, by counting multiples of each $`k`$. For the initial interval $`[1,T]`$ the term $`d/T`$ can be omitted. [Discriminant product and inversion](https://people.mpim-bonn.mpg.de/zagier/files/tex/ECMHirzebruchLecture/ECMHirzebruchLectureCorrected.pdf#page=18)

Let $`D_Y=\sum_{k\le Y}\varphi(k)`$ and choose $`Y`$ so $`D_Y\le d<D_{Y+1}`$. The decreasing weights $`1/k`$ give the upper bound

~~~math
 B(d)=\sum_{k\le Y}\frac{\varphi(k)}{k}
       +\frac{d-D_Y}{Y+1}
      =\left(\frac{2\sqrt3}{\pi}+o(1)\right)\sqrt d .
~~~

Indeed the largest possible value under the caps is obtained by filling the smallest indices first. The estimates $`D_Y=3Y^2/\pi^2+O(Y\log(2Y))`$ and $`\sum_{k\le Y}\varphi(k)/k=6Y/\pi^2+O(\log(2Y))`$ follow on summing $`\varphi(k)/k=\sum_{h\mid k}\mu(h)/h`$ and using $`\sum_h\mu(h)/h^2=6/\pi^2`$. This upper bound is asymptotically sharp. Take

~~~math
 L_Y=\mathop{\mathrm{lcm}}_{1\le k\le Y}(X^k-1)\in\mathbb F_2[X].
~~~

The multiplicity at a primitive odd-order $`r\le Y`$ is the largest power of two at most $`Y/r`$. Thus $`w_k=\varphi(k)`$ for $`k\le Y`$ and the other weights are zero.

These extremal reductions can come from monic irreducible reciprocal nontorsion integer polynomials with no root-of-unity quotient between distinct roots. For $`Y\ge2`$, $`d=D_Y`$ is even and $`L_Y`$ is reciprocal. At three prescribe the monic minimal polynomial of an element of order $`3^{d/2}+1`$ in $`\mathbb F_{3^d}`$; its degree is $`d`$ since every proper subfield has size at most $`3^{d/2}`$, and the $`3^{d/2}`$-power map is inversion. Lift both prescribed reductions by the Chinese remainder theorem, imposing reciprocity and constant term one. In degrees $`d\ge4`$, choose all coefficients of degrees $`2`$ through $`d-2`$ bounded and make the pair at degrees $`1`$ and $`d-1`$ equal and sufficiently large negative in the required residue class. On $`|X|=2`$ the degree-$`(d-1)`$ term strictly dominates the sum of the others, giving exactly one exterior root. Irreducibility follows at three, and moving one member of a putative torsion-ratio pair to the exterior root would produce a second exterior root. These examples concern the sharp dimension bound; no small Mahler measure is asserted for them. [Reciprocal lifting and separation of one exterior root](a-fixed-prime-period-test-and-its-simultaneous-escape.md#the-finite-generating-function-and-its-blind-spots)

## An ordinary subset-sum bound for two paired blocks

Now assume $`P`$ is monic irreducible and let $`\alpha`$ be a nontorsion root. Write $`A_j(\alpha)`$ for the ordinary subset sums of the first $`j`$ powers. Given $`k\ge1`$, $`u\ge k`$, $`t\ge d`$, set $`b=u+k`$. In the blocks starting at $`0,u`$ and of length $`k`$, use the same binary word. In the two blocks starting at $`b,b+t`$ and of length $`d`$, use another common binary word. All four blocks are disjoint. The resulting ordinary endpoints form

~~~math
 Z=(1+\alpha^u)A_k(\alpha)+\alpha^b(1+\alpha^t)A_d(\alpha).
~~~

Then

~~~math
 |Z|\ \ge\ 2^{s(u)-s(\gcd(u,t))}\,|A_k(\alpha)|.
~~~

In $`V/(X^u-1)`$ the first contribution vanishes. The $`d`$-bit words in the second cover all of $`V`$ before multiplication. Multiplication by $`X^b`$ is invertible. The image after multiplication by $`X^t-1`$ has dimension $`s(u)-s(\gcd(u,t))`$: the cokernel is the quotient by $`\bar P,X^u-1,X^t-1`$, and the two binomials have gcd $`X^{\gcd(u,t)}-1`$. Pick a representative for each image class. Its translate of $`(1+\alpha^u)A_k(\alpha)`$ has the original cardinality since $`\alpha`$ is nontorsion. These translates are disjoint by their image classes.

This counts actual endpoints even though the bits must be repeated on the specified pairs of blocks. For fixed $`P,k,u,t`$, it gives the same lower bound with $`\alpha`$ replaced by a nonzero root $`x\in\mathbb F_p`$ in the additive group $`C_p`$ at every sufficiently large such prime. Indeed the finite list of differences of the allowed words, and the differences at width $`k`$, lifts exactly after excluding the prime divisors of all nonzero resultants with $`P`$. A single split prime avoiding these divisors can be used for any finite collection of probes or sources. No assertion of uniform onset in those parameters is needed. [Transfer of ordinary binary partitions to a split prime](reading-the-dyadic-degree-from-ordinary-binary-partitions-in-one-prime-cycle.md#a-finite-cyclic-calculation-of-the-dyadic-coefficient)

For fixed $`u`$ write $`h=s(u)`$. The weights $`w_j`$ restricted to $`j\mid u`$ have total $`h`$. The same totient estimate shows that the average lost dimension $`s(\gcd(u,t))`$ over any $`T`$ consecutive positive strides $`t`$ is at most $`B(h)+h/T`$, with $`B(0)=0`$. For prime strides one can do better. For $`d`$ sufficiently large, write $`\mathcal E`$ for the primes $`d\le t\le2d`$ such that $`s(t)>s(1)`$. Each entails a distinct irreducible parity factor of primitive order $`t`$, of degree $`\mathop{\mathrm{ord}}_t(2)`$. For every integer $`v\ge1`$,

~~~math
 |\mathcal E|\le
 \frac{(\log 2)v(v+1)}{2\log d}+\frac{d}{v}.
~~~

Indeed primes of order at most $`v`$ divide $`\prod_{j=1}^v(2^j-1)`$; larger orders consume more than $`v`$ of the total degree apiece. Taking $`v=\lceil(d\log d)^{1/3}\rceil`$ proves the asserted bound, which is $`o(d/\log d)`$. For every prime in the complementary set we have $`s(\gcd(u,t))=s(1)\le1`$ regardless of $`u`$. The prime number theorem then supplies such strides in $`[d,2d]`$ for every sufficiently large $`d`$. If one additional free binary position is included past the four blocks, it restores the one bit when $`s(1)=1`$: its power is a unit and has image one in the remaining quotient $`\mathbb F_2[X]/(X-1)`$.

These exponential gains concern the number of available independent parity classes at a given stride. The degree may be small compared with the lengths of the four blocks, and $`s(u)`$ itself can be small at every stride comparable to the degree. They give no uniform positive exponent per original position in the unrestricted problem.

# The prime prefix attaining the cyclotomic cut constant

For a prime $p$ put

~~~math
 A_p=\prod_{\ell\le p}\frac{\ell}{\ell-1},\qquad
 B_p=\sum_{\ell\le p}\frac{\log\ell}{\ell-1},\qquad
 R_p=\frac{B_p}{A_p-1},
~~~

where the product and sum range over primes. Then the unique minimum of $R_p$ over all primes occurs at **4373**, and

~~~math
        0.5605219101182\lt R_{4373}<0.5605219101183 .
~~~

In particular the sharp universal first-slope bound given by half the least prime-prefix cut is $R_{4373}/2$. The exact value is the finite expression above with $p=4373$. [Why the prime-prefix minimum is the sharp lattice constant](the-exact-minimum-determinant-of-cyclotomic-relations.md#computing-the-cut-exactly)

Use the rational separator $c=560521915/10^9$. At a new prime $p$ write $A_-$ and $B_-$ for the preceding product and sum. The increments satisfy

~~~math
             \frac{B_p-B_-}{A_p-A_-}=\frac{\log p}{A_-}.
~~~

Thus once $R$ is above $c$, every subsequent increment with this slope above $c$ keeps it above $c$. The finite certificate checks the ratios themselves through $100000$ and then checks the increment slopes through $2^{26}$.

For $p\ge2^{26}$ the Rosser–Schoenfeld product bound gives

~~~math
 \frac{A_-}{\log p}\le\frac{A_p}{\log p}
       < e^\gamma\left(1+\frac1{2\log^2 p}\right)
       < \frac{17811}{10000}\frac{649}{648}<\frac1c .
~~~

Here $\gamma$ is Euler's constant, $\log p\ge26\log2>18$, and the cited inequality applies for $p\ge286$. For a rational check of $e^\gamma<17811/10000$, use $\gamma<\sum_{j=1}^{100000}1/j-\log100000$ and compare the right side to $\log(17811/10000)$. [Rosser and Schoenfeld, Theorem 8, (3.29), p. 70](https://projecteuclid.org/journals/illinois-journal-of-mathematics/volume-6/issue-1/Approximate-formulas-for-some-functions-of-prime-numbers/10.1215/ijm/1255631807.pdf#page=7)

The verifier encloses all logarithms and their partial sums and products between integer multiples of $2^{-80}$. For $1\le a/b\le2$, take $w=(a-b)/(a+b)$, so that $\log(a/b)=2\sum_{j\ge0}w^{2j+1}/(2j+1)$. After the first 30 terms the tail is at most $(9/4)3^{-61}<2^{-80}$. Rounding every retained term down therefore gives a lower bound and adding 31 units of the working scale gives an upper bound. Any integer argument is reduced by a power of two. Finite rational product and sum updates round outwards.

For each prime through $100000$ the script checks that $R_p>c$ except at $4373$, where it verifies the stated strict decimal enclosure. Above $100000$ it partitions the ordered primes into blocks of relative width at most $1/1000$. If $a$ is the lower endpoint and $b$ the last prime in a block, it checks $\log a>c A_b$ once for the entire block. This implies $\log p/A_->c$ at every prime in that block. The primes come from an integer sieve of Eratosthenes. [Reproduce the integer interval certificate](verify_cyclotomic_cut_minimum.py)

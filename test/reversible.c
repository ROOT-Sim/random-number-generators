/**
 * @file test/reversible.c
 *
 * @brief Test: reversible RNG operations
 *
 * SPDX-FileCopyrightText: 2008-2026 HPCS Group <rootsim@googlegroups.com>
 * SPDX-License-Identifier: GPL-3.0-only
 */
#include <test.h>
#include <ROOT-Sim/random.h>

#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

static int states_equal(const struct rng_t *a, const struct rng_t *b)
{
	return memcmp(a->state, b->state, sizeof(a->state)) == 0;
}

static int test_struct_size(_unused void *_)
{
	test_assert(sizeof(struct rng_t) == 4 * sizeof(uint64_t));
	return 0;
}

static int check_single_step_bijection(struct rng_t init)
{
	struct rng_t ctx = init;

	/* Forward then reverse */
	uint64_t v1 = RandomU64(&ctx);
	RandomReverse(&ctx);
	if(!states_equal(&ctx, &init))
		return 1;
	uint64_t v2 = RandomU64(&ctx);
	if(v1 != v2)
		return 1;

	/* Reverse then forward */
	ctx = init;
	RandomReverse(&ctx);
	(void)RandomU64(&ctx);
	if(!states_equal(&ctx, &init))
		return 1;

	return 0;
}

static int test_single_step_bijectivity(_unused void *_)
{
	struct rng_t ctx;

	/* Initialized stream */
	initialize_stream(0, &ctx);
	test_assert(check_single_step_bijection(ctx) == 0);
	initialize_stream(12345, &ctx);
	test_assert(check_single_step_bijection(ctx) == 0);

	/* All zeros */
	memset(&ctx, 0, sizeof(ctx));
	test_assert(check_single_step_bijection(ctx) == 0);

	/* All ones */
	memset(&ctx, 0xff, sizeof(ctx));
	test_assert(check_single_step_bijection(ctx) == 0);

	/* Single-bit states across all 256 bits */
	for(int word = 0; word < 4; word++) {
		for(int bit = 0; bit < 64; bit++) {
			memset(&ctx, 0, sizeof(ctx));
			ctx.state[word] = UINT64_C(1) << bit;
			test_assert(check_single_step_bijection(ctx) == 0);
		}
	}

	return 0;
}

static int test_multistep_rewind(_unused void *_)
{
	enum { N_STEPS = 100000 };
	struct rng_t ctx, saved;
	uint64_t *values = malloc(N_STEPS * sizeof(*values));
	test_assert(values != NULL);

	initialize_stream(7, &ctx);
	saved = ctx;

	for(uint64_t i = 0; i < N_STEPS; i++)
		values[i] = RandomU64(&ctx);

	RandomRewind(&ctx, N_STEPS);
	if(!states_equal(&ctx, &saved)) {
		free(values);
		return 1;
	}

	for(uint64_t i = 0; i < N_STEPS; i++) {
		if(RandomU64(&ctx) != values[i]) {
			free(values);
			return 1;
		}
	}

	free(values);
	return 0;
}

static int test_fixed_draw_macros(_unused void *_)
{
	struct rng_t ctx, saved;
	initialize_stream(42, &ctx);

	/* RandomU64 */
	saved = ctx;
	uint64_t u1 = RandomU64(&ctx);
	RandomU64Reverse(&ctx);
	test_assert(states_equal(&ctx, &saved));
	test_assert(RandomU64(&ctx) == u1);

	/* Random */
	saved = ctx;
	double r1 = Random(&ctx);
	RandomReverse(&ctx);
	test_assert(states_equal(&ctx, &saved));
	test_assert(Random(&ctx) == r1);

	/* Expent */
	saved = ctx;
	double e1 = Expent(&ctx, 3.5);
	ExpentReverse(&ctx);
	test_assert(states_equal(&ctx, &saved));
	test_assert(Expent(&ctx, 3.5) == e1);

	/* Poisson */
	saved = ctx;
	double p1 = Poisson(&ctx);
	PoissonReverse(&ctx);
	test_assert(states_equal(&ctx, &saved));
	test_assert(Poisson(&ctx) == p1);

	/* RandomRange */
	saved = ctx;
	int rr1 = RandomRange(&ctx, -10, 25);
	RandomRangeReverse(&ctx);
	test_assert(states_equal(&ctx, &saved));
	test_assert(RandomRange(&ctx, -10, 25) == rr1);

	/* RandomRangeNonUniform */
	saved = ctx;
	int rrn1 = RandomRangeNonUniform(&ctx, 100, 10, 50);
	RandomRangeNonUniformReverse(&ctx);
	test_assert(states_equal(&ctx, &saved));
	test_assert(RandomRangeNonUniform(&ctx, 100, 10, 50) == rrn1);

	/* Normal (Box-Muller, always 2 uniform draws) */
	saved = ctx;
	double n1 = Normal(&ctx);
	NormalReverse(&ctx);
	test_assert(states_equal(&ctx, &saved));
	test_assert(Normal(&ctx) == n1);

	return 0;
}

static int test_normal_distribution(_unused void *_)
{
	enum { N_SAMPLES = 100000 };
	struct rng_t ctx;
	initialize_stream(99, &ctx);

	double sum = 0.0;
	double sum_sq = 0.0;
	for(int i = 0; i < N_SAMPLES; i++) {
		double x = Normal(&ctx);
		test_assert(isfinite(x));
		sum += x;
		sum_sq += x * x;
	}

	double mean = sum / N_SAMPLES;
	double var = (sum_sq / N_SAMPLES) - (mean * mean);
	test_assert(mean >= -0.02 && mean <= 0.02);
	test_assert(var >= 0.97 && var <= 1.03);

	return 0;
}

static int test_gamma_count(_unused void *_)
{
	const unsigned orders[] = {1, 5, 6, 10, 50};
	struct rng_t ctx, saved, check;
	initialize_stream(123, &ctx);

	for(size_t k = 0; k < sizeof(orders) / sizeof(orders[0]); k++) {
		unsigned ia = orders[k];
		for(int i = 0; i < 500; i++) {
			saved = ctx;
			check = ctx;
			uint64_t steps = 0;

			double g1 = GammaCount(&ctx, ia, &steps);
			double g_ref = Gamma(&check, ia);
			test_assert(g1 == g_ref);
			test_assert(states_equal(&ctx, &check));
			if(ia < 6)
				test_assert(steps == ia);
			else
				test_assert(steps >= 3);

			RandomRewind(&ctx, steps);
			test_assert(states_equal(&ctx, &saved));

			double g2 = GammaCount(&ctx, ia, NULL);
			test_assert(g2 == g1);
			test_assert(states_equal(&ctx, &check));
		}
	}

	return 0;
}

static int test_zipf_count(_unused void *_)
{
	const struct {
		double skew;
		unsigned limit;
	} params[] = {
	    {1.5, 100},
	    {2.0, 1000},
	};
	struct rng_t ctx, saved, check;
	initialize_stream(456, &ctx);

	for(size_t k = 0; k < sizeof(params) / sizeof(params[0]); k++) {
		double skew = params[k].skew;
		unsigned limit = params[k].limit;
		for(int i = 0; i < 500; i++) {
			saved = ctx;
			check = ctx;
			uint64_t steps = 0;

			unsigned z1 = ZipfCount(&ctx, skew, limit, &steps);
			unsigned z_ref = Zipf(&check, skew, limit);
			test_assert(z1 == z_ref);
			test_assert(states_equal(&ctx, &check));
			test_assert(steps >= 2);

			RandomRewind(&ctx, steps);
			test_assert(states_equal(&ctx, &saved));

			unsigned z2 = ZipfCount(&ctx, skew, limit, NULL);
			test_assert(z2 == z1);
			test_assert(states_equal(&ctx, &check));
		}
	}

	return 0;
}

int main(void)
{
	set_master_seed(42);

	test("rng_t remains 32 bytes", test_struct_size, NULL);
	test("Single-step bijectivity (forward/reverse)", test_single_step_bijectivity, NULL);
	test("Multi-step rewind (100,000 steps)", test_multistep_rewind, NULL);
	test("Fixed-draw reverse macros", test_fixed_draw_macros, NULL);
	test("Box-Muller Normal() statistical sanity", test_normal_distribution, NULL);
	test("GammaCount() exact rewind", test_gamma_count, NULL);
	test("ZipfCount() exact rewind", test_zipf_count, NULL);
}

/**
 * @file src/xoroshiro.h
 *
 * @brief Xoroshiro RNG support functions
 *
 * Xoroshiro RNG support functions.
 *
 * SPDX-FileCopyrightText: 2008-2021 D. Blackman and S. Vigna <vigna@acm.org>
 * SPDX-License-Identifier: CC0-1.0
 * SPDX-FileCopyrightText: 2008-2026 HPCS Group <rootsim@googlegroups.com>
 * SPDX-License-Identifier: GPL-3.0-only
 */
#pragma once

#include <stdint.h>

#define rotl(x, k) (((x) << (k)) | ((x) >> (64 - (k))))
#define rotr(x, k) (((x) >> (k)) | ((x) << (64 - (k))))

#define random_u64(rng_s)                                                                                              \
	__extension__({                                                                                                \
		const uint64_t __res = rotl((rng_s)[1] * 5, 7) * 9;                                                    \
		const uint64_t __t = (rng_s)[1] << 17;                                                                 \
                                                                                                                       \
		(rng_s)[2] ^= (rng_s)[0];                                                                              \
		(rng_s)[3] ^= (rng_s)[1];                                                                              \
		(rng_s)[1] ^= (rng_s)[2];                                                                              \
		(rng_s)[0] ^= (rng_s)[3];                                                                              \
		(rng_s)[2] ^= __t;                                                                                     \
		(rng_s)[3] = rotl((rng_s)[3], 45);                                                                     \
                                                                                                                       \
		__res;                                                                                                 \
	})

#define random_u64_rev(rng_s)                                                                                          \
	do {                                                                                                           \
		const uint64_t __a3 = rotr((rng_s)[3], 45);                                                            \
		const uint64_t __s0 = (rng_s)[0] ^ __a3;                                                               \
		uint64_t __s1 = (rng_s)[1] ^ (rng_s)[2];                                                               \
		__s1 ^= __s1 << 17;                                                                                    \
		__s1 ^= __s1 << 34;                                                                                    \
		const uint64_t __s3 = __a3 ^ __s1;                                                                     \
		const uint64_t __s2 = (rng_s)[1] ^ __s1 ^ __s0;                                                        \
                                                                                                                       \
		(rng_s)[0] = __s0;                                                                                     \
		(rng_s)[1] = __s1;                                                                                     \
		(rng_s)[2] = __s2;                                                                                     \
		(rng_s)[3] = __s3;                                                                                     \
	} while(0)

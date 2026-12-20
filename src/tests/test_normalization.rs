use crate::normalization::*;

mod scale_factor_tests {
    use super::*;

    fn sf(method: Normalization, preset: Option<f32>) -> Result<f32, NormalizationError> {
        // 1000 mapped reads; 4000 counts summed over bins of 10 bp (e.g. reads spanning ~4 bins)
        scale_factor(method, 1000, 4000, 10, 10000, 20.0, preset)
    }

    #[test]
    fn test_scale_factor_rpkm() {
        assert_eq!(sf(Normalization::Rpkm, None).unwrap(), 99999.99);
    }

    #[test]
    fn test_scale_factor_cpm() {
        assert_eq!(sf(Normalization::Cpm, None).unwrap(), 999.99994);
    }

    #[test]
    fn test_scale_factor_bpm() {
        // 1e6 / sum of binned counts, not 1e6 / mapped reads (which is CPM).
        assert_eq!(sf(Normalization::Bpm, None).unwrap(), 250.0);
    }

    #[test]
    fn test_scale_factor_bpm_ignores_mapped_and_binsize() {
        for (mapped, binsize) in [(1000, 10), (5, 10), (1000, 1), (1000, 50_000)] {
            assert_eq!(
                scale_factor(Normalization::Bpm, mapped, 4000, binsize, 10000, 20.0, None),
                Ok(250.0)
            );
        }
    }

    #[test]
    fn test_scale_factor_bpm_large_bin_sum() {
        // Above u32::MAX, e.g. 100M fragments of 200 bp at --binSize 1.
        let sf = scale_factor(
            Normalization::Bpm,
            100_000_000,
            20_000_000_000,
            1,
            0,
            0.0,
            None,
        )
        .unwrap();
        assert_eq!(sf, 5e-5);
    }

    #[test]
    fn test_scale_factor_rpgc() {
        assert_eq!(sf(Normalization::Rpgc, None).unwrap(), 0.5);
    }

    #[test]
    fn test_scale_factor_none() {
        assert_eq!(sf(Normalization::None, None).unwrap(), 1.0);
    }

    #[test]
    fn test_preset_scalefactor() {
        assert_eq!(sf(Normalization::Rpkm, Some(5.5)).unwrap(), 5.5);
    }

    #[test]
    fn test_rpgc_needs_genome_size() {
        assert_eq!(
            scale_factor(Normalization::Rpgc, 1000, 4000, 10, 0, 20.0, None),
            Err(NormalizationError::MissingEffectiveGenomeSize)
        );
    }

    #[test]
    fn test_preset_skips_rpgc_genome_size_check() {
        assert_eq!(
            scale_factor(Normalization::Rpgc, 1000, 4000, 10, 0, 20.0, Some(2.0)),
            Ok(2.0)
        );
    }

    #[test]
    fn test_zero_mapped_reads_gives_non_finite() {
        // Same as previous releases: no error, the scale factor is inf.
        for m in [Normalization::Rpkm, Normalization::Cpm, Normalization::Rpgc] {
            let sf = scale_factor(m, 0, 0, 10, 10000, 20.0, None).unwrap();
            assert!(!sf.is_finite(), "{:?} with zero mapped reads gave {}", m, sf);
        }
    }

    #[test]
    fn test_bpm_zero_bin_sum_is_error() {
        // mapped > 0 but no bin hit (e.g. --region where every read crosses the edge)
        for mapped in [0, 1000] {
            assert_eq!(
                scale_factor(Normalization::Bpm, mapped, 0, 10, 10000, 20.0, None),
                Err(NormalizationError::NoBinnedCounts)
            );
        }
    }

    #[test]
    fn test_zero_mapped_reads_ok_for_none_and_preset() {
        assert_eq!(scale_factor(Normalization::None, 0, 0, 10, 10000, 20.0, None), Ok(1.0));
        assert_eq!(scale_factor(Normalization::Cpm, 0, 0, 10, 10000, 20.0, Some(3.0)), Ok(3.0));
    }
}

mod parse_tests {
    use super::*;

    #[test]
    fn test_parse_normalization() {
        assert_eq!("RPGC".parse::<Normalization>(), Ok(Normalization::Rpgc));
        assert_eq!("None".parse::<Normalization>(), Ok(Normalization::None));
        assert!(matches!(
            "rpkm".parse::<Normalization>(),
            Err(NormalizationError::UnknownMethod { .. })
        ));
    }

    #[test]
    fn test_parse_scale_factors_method() {
        assert_eq!("readCount".parse::<ScaleFactorsMethod>(), Ok(ScaleFactorsMethod::ReadCount));
        assert!(matches!(
            "bogus".parse::<ScaleFactorsMethod>(),
            Err(NormalizationError::UnknownMethod { .. })
        ));
    }
}

mod bamcompare_scale_factor_tests {
    use super::*;

    fn samples() -> [SampleStats; 2] {
        [
            SampleStats { mapped: 1000, readlen: 20.0, bin_sum: 4000 },
            SampleStats { mapped: 2000, readlen: 20.0, bin_sum: 2000 },
        ]
    }

    #[test]
    fn test_bamcompare_readcount() {
        let (sf1, sf2) = scale_factor_bamcompare(
            ScaleFactorsMethod::ReadCount,
            samples(),
            10,
            10000,
            Normalization::Rpkm,
        )
        .unwrap();
        assert_eq!(sf1, 1.0);
        assert_eq!(sf2, 0.5);
    }

    #[test]
    fn test_bamcompare_independent_norm() {
        let (sf1, sf2) = scale_factor_bamcompare(
            ScaleFactorsMethod::None,
            samples(),
            10,
            10000,
            Normalization::Cpm,
        )
        .unwrap();
        assert_eq!(sf1, 999.99994);
        assert!((sf2 - 500.0).abs() < 1e-3, "sf2 = {sf2}");
    }

    #[test]
    fn test_bamcompare_independent_bpm() {
        let (sf1, sf2) = scale_factor_bamcompare(
            ScaleFactorsMethod::None,
            samples(),
            10,
            10000,
            Normalization::Bpm,
        )
        .unwrap();
        assert_eq!(sf1, 250.0);
        assert_eq!(sf2, 500.0);
    }

    #[test]
    fn test_bamcompare_rpgc_needs_genome_size() {
        assert_eq!(
            scale_factor_bamcompare(
                ScaleFactorsMethod::None,
                samples(),
                10,
                0,
                Normalization::Rpgc,
            ),
            Err(NormalizationError::MissingEffectiveGenomeSize)
        );
    }
}

mod bamcompare_zero_reads_tests {
    use super::*;

    #[test]
    fn test_readcount_with_an_empty_sample() {
        // Same as previous releases: 0/0 for the empty sample, 0/2000 for the other.
        let samples = [
            SampleStats { mapped: 0, readlen: 20.0, bin_sum: 0 },
            SampleStats { mapped: 2000, readlen: 20.0, bin_sum: 2000 },
        ];
        let (sf1, sf2) =
            scale_factor_bamcompare(ScaleFactorsMethod::ReadCount, samples, 10, 10000, Normalization::None)
                .unwrap();
        assert!(sf1.is_nan(), "expected NaN, got {}", sf1);
        assert_eq!(sf2, 0.0);
    }
}

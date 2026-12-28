use crate::covcalc::{Region, Revalue};
use crate::filtering::{Alignmentfilters, BlacklistIndex};

fn region(chrom: &str, start: u32, end: u32) -> Region {
    Region {
        chrom: chrom.to_string(),
        start: Revalue::U(start),
        end: Revalue::U(end),
        score: String::from("."),
        strand: String::from("+"),
        name: String::from("test"),
        regionlength: end - start,
    }
}

mod blacklist_index_tests {
    use super::*;

    #[test]
    fn test_contains_inside_region() {
        let regions = vec![region("chr1", 100, 200)];
        let idx = BlacklistIndex::from_regions(&regions);
        assert!(idx.contains("chr1", 150));
    }

    #[test]
    fn test_contains_at_region_boundaries() {
        let regions = vec![region("chr1", 100, 200)];
        let idx = BlacklistIndex::from_regions(&regions);
        assert!(idx.contains("chr1", 100));
        assert!(idx.contains("chr1", 199));
        assert!(!idx.contains("chr1", 200)); // BED end is exclusive
    }

    #[test]
    fn test_overlaps_half_open() {
        let idx = BlacklistIndex::from_regions(&[region("chr1", 100, 200)]);
        assert!(!idx.overlaps("chr1", 50, 100)); // adjacent, no overlap
        assert!(idx.overlaps("chr1", 50, 101));
        assert!(idx.overlaps("chr1", 90, 300)); // read spans the whole region
        assert!(!idx.overlaps("chr1", 200, 250));
    }

    #[test]
    fn test_does_not_contain_outside_region() {
        let regions = vec![region("chr1", 100, 200)];
        let idx = BlacklistIndex::from_regions(&regions);
        assert!(!idx.contains("chr1", 99));
        assert!(!idx.contains("chr1", 201));
    }

    #[test]
    fn test_unknown_chrom_returns_false() {
        let regions = vec![region("chr1", 100, 200)];
        let idx = BlacklistIndex::from_regions(&regions);
        assert!(!idx.contains("chr2", 150));
    }

    #[test]
    fn test_multiple_non_overlapping_regions() {
        let regions = vec![region("chr1", 100, 200), region("chr1", 500, 600)];
        let idx = BlacklistIndex::from_regions(&regions);
        assert!(idx.contains("chr1", 550));
        assert!(!idx.contains("chr1", 300));
    }

    #[test]
    fn test_unsorted_input_regions_are_handled() {
        let regions = vec![region("chr1", 500, 600), region("chr1", 100, 200)];
        let idx = BlacklistIndex::from_regions(&regions);
        assert!(idx.contains("chr1", 150));
        assert!(idx.contains("chr1", 550));
    }

    #[test]
    fn test_nested_regions() {
        let regions = vec![
            region("chr1", 100, 1000),
            region("chr1", 200, 300),
            region("chr1", 400, 500),
        ];
        let idx = BlacklistIndex::from_regions(&regions);
        assert!(idx.contains("chr1", 350));
        assert!(idx.contains("chr1", 700));
        assert!(!idx.contains("chr1", 1001));
    }

    #[test]
    fn test_empty_index_never_contains() {
        let idx = BlacklistIndex::from_regions(&[]);
        assert!(!idx.contains("chr1", 1));
    }
}

mod alignmentfilters_new_tests {
    use super::*;

    #[test]
    fn test_defaults_disable_filter_and_manipulate() {
        let af = Alignmentfilters::new(
            None, None, None, None, None, None, None, None, None, None, None, None,
        );
        assert!(!af.filter);
        assert!(!af.manipulate);
    }

    #[test]
    fn test_min_mapping_quality_enables_filter() {
        let af = Alignmentfilters::new(
            None,
            Some(10),
            None,
            None,
            None,
            None,
            None,
            None,
            None,
            None,
            None,
            None,
        );
        assert!(af.filter);
        assert!(!af.manipulate);
        assert_eq!(af.minmappingquality, 10);
    }

    #[test]
    fn test_blacklist_enables_filter() {
        let regions = vec![region("chr1", 100, 200)];
        let af = Alignmentfilters::new(
            Some(regions),
            None,
            None,
            None,
            None,
            None,
            None,
            None,
            None,
            None,
            None,
            None,
        );
        assert!(af.filter);
    }

    #[test]
    fn test_extendreads_enables_manipulate_and_defaults_to_auto() {
        let af = Alignmentfilters::new(
            None,
            None,
            None,
            None,
            None,
            None,
            None,
            None,
            None,
            Some(true),
            None,
            None,
        );
        assert!(af.manipulate);
        assert!(af.extendreads);
        assert!(af.extendreads_auto);
    }

    #[test]
    fn test_extendreads_with_explicit_len_disables_auto() {
        let af = Alignmentfilters::new(
            None,
            None,
            None,
            None,
            None,
            None,
            None,
            None,
            None,
            Some(true),
            Some(150),
            None,
        );
        assert!(af.manipulate);
        assert!(!af.extendreads_auto);
        assert_eq!(af.extendreadslen, 150);
    }

    #[test]
    fn test_offset_enables_manipulate_only() {
        let af = Alignmentfilters::new(
            None,
            None,
            None,
            None,
            None,
            None,
            None,
            Some((1, 2)),
            None,
            None,
            None,
            None,
        );
        assert!(af.manipulate);
        assert!(!af.filter);
    }

    #[test]
    fn test_mnase_enables_manipulate_only() {
        let af = Alignmentfilters::new(
            None,
            None,
            None,
            None,
            None,
            None,
            Some(true),
            None,
            None,
            None,
            None,
            None,
        );
        assert!(af.manipulate);
        assert!(!af.filter);
    }

    #[test]
    fn test_centerreads_alone_does_not_enable_manipulate() {
        let af = Alignmentfilters::new(
            None,
            None,
            None,
            None,
            None,
            None,
            None,
            None,
            None,
            None,
            None,
            Some(true),
        );
        assert!(!af.manipulate);
    }

    #[test]
    fn test_filterrnastrand_enables_filter() {
        let af = Alignmentfilters::new(
            None,
            None,
            None,
            None,
            None,
            None,
            None,
            None,
            Some(String::from("forward")),
            None,
            None,
            None,
        );
        assert!(af.filter);
    }
}

mod mnase_centre_tests {
    use super::*;
    use rust_htslib::bam::record::{Cigar, CigarString, Record};

    fn mnase_filters() -> Alignmentfilters {
        Alignmentfilters::new(
            None,
            None,
            None,
            None,
            None,
            None,
            Some(true), // MNase mode
            None,
            None,
            None,
            None,
            None,
        )
    }

    fn proper_pair_forward_read(pos: i64, insert_size: i64) -> Record {
        let mut rec = Record::new();
        rec.set(
            b"frag",
            Some(&CigarString(vec![Cigar::Match(50)])),
            &[b'A'; 50],
            &[30u8; 50],
        );
        rec.set_tid(0);
        rec.set_pos(pos);
        rec.set_flags(99); // paired, proper pair, mate reverse, first in pair
        rec.set_mtid(0);
        rec.set_mpos(pos + insert_size - 50);
        rec.set_insert_size(insert_size);
        rec
    }

    #[test]
    fn test_mnase_even_fragment_two_central_bases() {
        // fragment [100, 250): central bases 174 and 175
        let af = mnase_filters();
        let rec = proper_pair_forward_read(100, 150);
        assert_eq!(af.manipulate_record(&rec), Some(vec![174, 175]));
    }

    #[test]
    fn test_mnase_odd_fragment_three_central_bases() {
        // fragment [100, 249): centre 174, documented bases 173, 174, 175
        let af = mnase_filters();
        let rec = proper_pair_forward_read(100, 149);
        assert_eq!(af.manipulate_record(&rec), Some(vec![173, 174, 175]));
        // fragment [1000, 1131): centre 1065
        let rec = proper_pair_forward_read(1000, 131);
        assert_eq!(af.manipulate_record(&rec), Some(vec![1064, 1065, 1066]));
    }

    #[test]
    fn test_mnase_fetch_padding() {
        // The last central base of a 201 bp fragment lies 101 bp past its forward mate.
        let mut af = mnase_filters();
        af.maxfraglen = 201;
        let rec = proper_pair_forward_read(1000, 201);
        assert_eq!(af.manipulate_record(&rec).unwrap().last(), Some(&1101));
        assert_eq!(af.fetch_padding(), 101);
    }
}

mod fraglen_filter_tests {
    use super::*;
    use rust_htslib::bam::record::{Cigar, CigarString, Record};

    fn fraglen_filters(min: Option<u32>, max: Option<u32>) -> Alignmentfilters {
        Alignmentfilters::new(
            None, None, None, None, min, max, None, None, None, None, None, None,
        )
    }

    fn read(flags: u16, insert_size: i64) -> Record {
        let mut rec = Record::new();
        rec.set(
            b"r",
            Some(&CigarString(vec![Cigar::Match(50)])),
            &[b'A'; 50],
            &[30u8; 50],
        );
        rec.set_tid(0);
        rec.set_pos(100);
        rec.set_flags(flags);
        rec.set_insert_size(insert_size);
        rec
    }

    #[test]
    fn test_min_only_keeps_longer_fragments() {
        let af = fraglen_filters(Some(100), None);
        assert!(!af.filter_record(&read(99, 150), "chr1"));
        assert!(af.filter_record(&read(99, 50), "chr1"));
    }

    #[test]
    fn test_min_only_single_end() {
        let af = fraglen_filters(Some(30), None);
        assert!(!af.filter_record(&read(0, 0), "chr1"));
    }

    #[test]
    fn test_max_only_drops_longer_fragments() {
        let af = fraglen_filters(None, Some(200));
        assert!(!af.filter_record(&read(99, 150), "chr1"));
        assert!(af.filter_record(&read(99, 250), "chr1"));
    }

    #[test]
    fn test_min_and_max() {
        let af = fraglen_filters(Some(100), Some(200));
        assert!(!af.filter_record(&read(99, 150), "chr1"));
        assert!(af.filter_record(&read(99, 50), "chr1"));
        assert!(af.filter_record(&read(99, 250), "chr1"));
    }
}

mod extendreads_tests {
    use super::*;
    use rust_htslib::bam::record::{Cigar, CigarString, Record};

    fn extend_filters(extendreadslen: Option<u32>) -> Alignmentfilters {
        Alignmentfilters::new(
            None,
            None,
            None,
            None,
            None,
            None,
            None,
            None,
            None,
            Some(true), // extendReads
            extendreadslen,
            None,
        )
    }

    // The two mates (50 bp each) of a proper pair spanning [start, start + fraglen).
    fn proper_pair(start: i64, fraglen: i64) -> (Record, Record) {
        let mate = |flags: u16, pos: i64, mpos: i64, insert_size: i64| {
            let mut rec = Record::new();
            rec.set(
                b"frag",
                Some(&CigarString(vec![Cigar::Match(50)])),
                &[b'A'; 50],
                &[30u8; 50],
            );
            rec.set_tid(0);
            rec.set_pos(pos);
            rec.set_flags(flags);
            rec.set_mtid(0);
            rec.set_mpos(mpos);
            rec.set_insert_size(insert_size);
            rec
        };
        let end = start + fraglen - 50;
        (mate(99, start, end, fraglen), mate(147, end, start, -fraglen))
    }

    #[test]
    fn test_mates_extend_to_their_fragment() {
        // 600 bp is exactly 4x the fragment length of 150
        let af = extend_filters(Some(150));
        let (fwd, rev) = proper_pair(1000, 600);
        assert_eq!(af.manipulate_record(&fwd), Some((1000..1600).collect()));
        assert_eq!(af.manipulate_record(&rev), Some((1000..1600).collect()));
    }

    #[test]
    fn test_fetch_padding_with_huge_lengths() {
        let mut af = extend_filters(Some(150));
        assert_eq!(af.fetch_padding(), 600);
        af.maxfraglen = u32::MAX;
        assert_eq!(af.fetch_padding(), u32::MAX);
        assert_eq!(extend_filters(Some(1 << 30)).fetch_padding(), u32::MAX);
    }

    #[test]
    fn test_mates_too_far_apart_extend_like_single_end_reads() {
        let (fwd, rev) = proper_pair(1000, 601);
        let given = extend_filters(Some(150));
        // The fragment length estimated from the data, see set_extendreadslen
        let mut estimated = extend_filters(None);
        estimated.extendreadslen = 150;
        for af in [given, estimated] {
            assert_eq!(af.manipulate_record(&fwd), Some((1000..1150).collect()));
            assert_eq!(af.manipulate_record(&rev), Some((1451..1601).collect()));
        }
    }

    #[test]
    fn test_max_fragment_length_replaces_the_4x_limit() {
        let mut af = extend_filters(Some(150));
        af.maxfraglen = 1000;
        let (fwd, rev) = proper_pair(1000, 700);
        assert_eq!(af.manipulate_record(&fwd), Some((1000..1700).collect()));
        assert_eq!(af.manipulate_record(&rev), Some((1000..1700).collect()));
        assert_eq!(af.fetch_padding(), 1000);
    }

    #[test]
    fn test_proper_pair_flag_alone_is_not_enough() {
        // This reverse mate lies before its mate, so it is extended like a single-end read.
        let af = extend_filters(Some(150));
        let (_, mut rev) = proper_pair(1000, 550);
        rev.set_pos(1000);
        rev.set_mpos(1500);
        assert_eq!(af.manipulate_record(&rev), Some((900..1050).collect()));
    }

    #[test]
    fn test_fetch_padding_covers_single_end_extension() {
        // A --maxFragmentLength below the extension length must not shrink the padding.
        let mut af = extend_filters(Some(300));
        af.maxfraglen = 100;
        assert_eq!(af.fetch_padding(), 300);
    }

    #[test]
    fn test_fetch_padding_with_offset_only() {
        // --Offset only selects bases within the read itself.
        let af = Alignmentfilters::new(
            None,
            None,
            None,
            None,
            None,
            None,
            None,
            Some((12, 0)), // --Offset 12
            None,
            None,
            None,
            None,
        );
        assert_eq!(af.fetch_padding(), 1);
    }
}

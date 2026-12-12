// Retain exposure targets and background markers so the model can estimate cross-lipid covariance.
using System;
using System.Collections.Generic;
using System.Globalization;
using System.IO;
using System.IO.Compression;
using System.Linq;

public static class JointLipidMarkers
{
    public static int ScanGeneRisk(string source, string targets, string background, string output)
    {
        var positions = File.ReadLines(targets).Skip(1).Select(s => s.Split('\t'))
            .Select(f => f[1] + "\t" + f[2]).ToHashSet();
        foreach (var row in File.ReadLines(background).Skip(1))
        {
            var f = row.Split('\t');
            positions.Add(f[0] + "\t" + f[1]);
        }
        using var stream = File.OpenRead(source);
        using var gzip = new GZipStream(stream, CompressionMode.Decompress);
        using var reader = new StreamReader(gzip);
        using var writer = new StreamWriter(output);
        string header = reader.ReadLine();
        if (header == null || !header.StartsWith("chromosome\tbase_pair_location\teffect_allele\tother_allele\t"))
            throw new InvalidDataException("Unexpected GeneRISK summary header");
        writer.WriteLine(header);
        int n = 0;
        string rowText;
        while ((rowText = reader.ReadLine()) != null)
        {
            int j = rowText.IndexOf('\t', rowText.IndexOf('\t') + 1);
            if (j < 0 || !positions.Contains(rowText.Substring(0,j))) continue;
            writer.WriteLine(rowText);
            n++;
        }
        return n;
    }
    // Collect exposure estimates at the joint leads and at genome-spaced reference markers.
    public static int Scan(string source, string targets, string output, string markers)
    {
        var positions = File.ReadLines(targets).Skip(1).Select(s => s.Split('\t'))
            .Select(a => a[1] + "\t" + a[2]).ToHashSet();
        var grid = new Dictionary<(int chr, int bin), (int distance, string row)>();
        using var file = File.OpenRead(source);
        using var gzip = new GZipStream(file, CompressionMode.Decompress);
        using var reader = new StreamReader(gzip);
        using var writer = new StreamWriter(output);
        string header = reader.ReadLine();
        if (header == null || !header.StartsWith("chrom\tpos\tref\talt\trsids\t"))
            throw new InvalidDataException("Unexpected METSIM summary header");
        writer.WriteLine(header);
        string line;
        int matched = 0;
        while ((line = reader.ReadLine()) != null)
        {
            int first = line.IndexOf('\t'), second = line.IndexOf('\t', first + 1);
            if (first < 0 || second < 0) throw new InvalidDataException("Malformed record");
            if (positions.Contains(line.Substring(0, second))) { writer.WriteLine(line); matched++; }
            if (!int.TryParse(line.AsSpan(0, first), out int chr) || chr < 1 || chr > 22 ||
                chr == 6 || chr == 8 || chr == 11 || chr == 16) continue;
            if (!int.TryParse(line.AsSpan(first + 1, second - first - 1), out int bp)) continue;
            // One common SNP nearest to the midpoint of each 1 Mb bin; choose without using z.
            int bin = bp / 1000000, distance = Math.Abs(bp % 1000000 - 500000);
            if (distance > 10000) continue;
            var fields = line.Split('\t');
            if (fields[2].Length != 1 || fields[3].Length != 1 || !fields[4].StartsWith("rs") ||
                !double.TryParse(fields[9], NumberStyles.Float, CultureInfo.InvariantCulture, out double maf) ||
                maf < .05 || maf > .5) continue;
            var key = (chr, bin);
            if (!grid.TryGetValue(key, out var old) || distance < old.distance ||
                (distance == old.distance && String.CompareOrdinal(line, old.row) < 0))
                grid[key] = (distance, line);
        }
        using var background = new StreamWriter(markers);
        background.WriteLine(header);
        foreach (var entry in grid.OrderBy(e => e.Key.chr).ThenBy(e => e.Key.bin))
            background.WriteLine(entry.Value.row);
        return matched;
    }
}

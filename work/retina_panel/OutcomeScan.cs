// Extract candidate positions from the imaging and disease releases; downstream code checks allele identity.
using System;
using System.Collections.Generic;
using System.Formats.Tar;
using System.IO;
using System.IO.Compression;
using System.Linq;

public static class OutcomeScan
{
    private static void Select(Stream source, string output, string header, Func<string, bool> keep)
    {
        using var reader = new StreamReader(source, leaveOpen: true);
        if (reader.ReadLine() != header) throw new InvalidDataException("Unexpected schema: " + output);
        using var writer = new StreamWriter(output + ".partial");
        writer.WriteLine(header);
        string line;
        while ((line = reader.ReadLine()) != null)
            if (keep(line)) writer.WriteLine(line);
        writer.Close();
        File.Move(output + ".partial", output, true);
    }

    public static void Fundus(string archive, string targets, string dest)
    {
        var snps = File.ReadLines(targets).Skip(1).Select(row => row.Split('\t')[0]).ToHashSet();
        string suffix = "__gwas_sumstats.tsv";
        using var file = File.OpenRead(archive);
        using var gzip = new GZipStream(file, CompressionMode.Decompress);
        using var tar = new TarReader(gzip);
        var names = new HashSet<string>();
        TarEntry member;
        while ((member = tar.GetNextEntry()) != null)
        {
            var name = Path.GetFileName(member.Name);
            if (!name.EndsWith(suffix) || name.StartsWith("._") || member.DataStream == null) continue;
            name = name.Substring(0, name.Length - suffix.Length);
            if (!names.Add(name)) throw new InvalidDataException("Duplicate trait " + name);
            Select(member.DataStream, Path.Combine(dest, "fundus_" + name + ".tsv"),
                "rsid\tA1\tA2\tP\tbeta\tse\tN\taf\tinfo\tchr\tpos",
                line => { int tab = line.IndexOf('\t'); return tab > 0 && snps.Contains(line.Substring(0,tab)); });
        }
        if (names.Count != 17) throw new InvalidDataException("Unexpected number of fundus traits: " + names.Count);
    }

    public static void Position(string source, string targets, string dest, bool amd)
    {
        var positions = File.ReadLines(targets).Skip(1).Select(row => row.Split('\t'))
            .Select(f => (int.Parse(f[1]),int.Parse(f[amd ? 2 : 3]))).ToHashSet();
        string header = amd
          ? "#chrom\tpos\tref\talt\trsids\tnearest_genes\tpval\tmlogp\tbeta\tsebeta\taf_alt\taf_alt_cases\taf_alt_controls"
          : "chr\tpos\tref\talt\tp\tbeta\tse\teaf\tn";
        using var file = File.OpenRead(source);
        using var gzip = new GZipStream(file, CompressionMode.Decompress);
        Select(gzip, dest, header, line => {
            int a = line.IndexOf('\t'), b = line.IndexOf('\t',a+1);
            return a > 0 && b > a && int.TryParse(line.AsSpan(0,a),out int chr)
                && int.TryParse(line.AsSpan(a+1,b-a-1),out int pos) && positions.Contains((chr,pos));
        });
    }
}

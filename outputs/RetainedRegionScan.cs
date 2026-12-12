// FinnGen and METSIM have distinct column layouts. Select the window coordinates for each source.
using System;
using System.Diagnostics;
using System.IO;
using System.IO.Compression;
using System.Linq;

public static class RetainedRegionScan
{
    public static int Chd(string source, string target, string windows)
        => ScanCompressed(source, target, windows, 5, "#chrom\tpos\t");

    public static int Metsim(string source, string target, string windows)
        => ScanCompressed(source, target, windows, 2, "chrom\tpos\tref\talt\t");

    private static int ScanCompressed(string source, string target, string windows,
                                      int boundColumn, string expectedHeader)
    {
        using var file = File.OpenRead(source);
        using var gzip = new GZipStream(file, CompressionMode.Decompress);
        using var reader = new StreamReader(gzip);
        return Scan(reader, target, windows, boundColumn, 0, 1, expectedHeader);
    }

    public static int Retina(string source, string target, string windows)
    {
        var start = new ProcessStartInfo("tar") {
            UseShellExecute = false, RedirectStandardOutput = true, RedirectStandardError = true
        };
        foreach (string arg in new[] { "-xOf", source, "medianDiameter_artery__gwas_sumstats.tsv" })
            start.ArgumentList.Add(arg);
        using var tar = Process.Start(start);
        var error = tar.StandardError.ReadToEndAsync();
        int rows = Scan(tar.StandardOutput, target, windows, 3, 9, 10, "rsid\tA1\tA2\t");
        tar.WaitForExit();
        if (tar.ExitCode != 0) throw new IOException(error.GetAwaiter().GetResult());
        return rows;
    }

    private static int Scan(StreamReader reader, string target, string windows, int boundColumn,
                            int chrColumn, int posColumn, string expectedHeader)
    {
        var regions = File.ReadLines(windows).Skip(1).Select(line => line.Split('\t'))
            .Select(row => (chr: int.Parse(row[1]), lo: int.Parse(row[boundColumn]),
                            hi: int.Parse(row[boundColumn + 1]))).ToArray();
        using var writer = new StreamWriter(target);
        string header = reader.ReadLine();
        if (header == null || !header.StartsWith(expectedHeader, StringComparison.Ordinal))
            throw new InvalidDataException("Unexpected summary-statistics header");
        writer.WriteLine(header);
        int count = 0;
        string line;
        while ((line = reader.ReadLine()) != null)
        {
            var fields = line.Split('\t', posColumn + 2);
            if (fields.Length <= posColumn || !int.TryParse(fields[chrColumn], out int chr) ||
                !int.TryParse(fields[posColumn], out int pos)) continue;
            foreach (var region in regions)
            {
                if (chr != region.chr || pos < region.lo || pos > region.hi) continue;
                writer.WriteLine(line);
                count++;
                break;
            }
        }
        if (count == 0) throw new InvalidDataException("No regional variants extracted");
        return count;
    }
}

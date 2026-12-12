// Stream a Canadian summary file and retain the rows needed for target lookups and the background panel.
using System;
using System.Collections.Generic;
using System.Globalization;
using System.IO;
using System.IO.Compression;
using System.Linq;

public static class CanadianScan
{
    public static long Extract(string src, string output, string targets, string background, bool includeHits)
    {
        var keep = File.ReadLines(targets).Skip(1).Select(s => s.Split('\t'))
            .Select(v => v[1]+"\t"+v[2]).ToHashSet();
        foreach (var s in File.ReadLines(background).Skip(1)) {
            var v = s.Split('\t');
            keep.Add(v[0]+"\t"+v[1]);
        }
        const string header = "chromosome\tbase_pair_location\teffect_allele\tother_allele\teffect_allele_frequency\tbeta\tstandard_error\tp_value\tvariant_id";
        using var file=File.OpenRead(src);
        using var gz=new GZipStream(file,CompressionMode.Decompress);
        using var reader=new StreamReader(gz);
        using var writer=new StreamWriter(output+".partial");
        if(reader.ReadLine()!=header) throw new InvalidDataException("Unexpected Canadian columns");
        writer.WriteLine(header);
        long count=0;
        string line;
        while((line=reader.ReadLine())!=null) {
            count++;
            int end=line.IndexOf('\t',line.IndexOf('\t')+1);
            bool selected=keep.Contains(line.Substring(0,end));
            if (!selected && includeHits) {
                int last=line.LastIndexOf('\t'), first=line.LastIndexOf('\t',last-1)+1;
                selected=double.TryParse(line.AsSpan(first,last-first),NumberStyles.Float,
                          CultureInfo.InvariantCulture,out double p) && p>=0 && p<5e-8;
            }
            if(selected) writer.WriteLine(line);
        }
        writer.Close();
        File.Move(output+".partial",output,true);
        return count;
    }
}

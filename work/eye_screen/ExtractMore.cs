// Each manifest entry supplies the assay-specific point targets and intervals for one GWAS scan.
using System;
using System.IO;
using System.IO.Compression;
using System.Collections.Generic;
using System.Threading.Tasks;
public static class EyeRegions {
 public static void Scan(string dir){
  var files=File.ReadAllLines(Path.Combine(dir,"manifest.tsv"));
  Parallel.For(1,files.Length,new ParallelOptions{MaxDegreeOfParallelism=6},i=>{
   string[] m=files[i].Split('\t'); string id=m[0], path=m[4]; bool qi=m[2]=="Qiang UKB";
   var points=new HashSet<long>();
   var ranges=new Dictionary<int,List<(int,int)>>();
   foreach(string row in File.ReadLines(Path.Combine(dir,id+"_targets.tsv"))){
    string[] p=row.Split('\t'); if(!int.TryParse(p[0],out int c))continue;
    int lo=int.Parse(p[1]),hi=int.Parse(p[2]);
    if(lo==hi)points.Add(((long)c<<32)+lo);
    else{if(!ranges.ContainsKey(c))ranges[c]=new List<(int,int)>();ranges[c].Add((lo,hi));}
   }
   using var reader=new StreamReader(new GZipStream(File.OpenRead(path),CompressionMode.Decompress));
   using var writer=new StreamWriter(Path.Combine(dir,id+"_rows.tsv"));
   writer.WriteLine(reader.ReadLine());string line;
   while((line=reader.ReadLine())!=null){
    int start=qi?line.IndexOf('\t')+1:0, end=line.IndexOf('\t',start);
    if(end<0||!int.TryParse(line.AsSpan(start,end-start),out int c))continue;
    int end2=line.IndexOf('\t',end+1);
    if(end2<0||!int.TryParse(line.AsSpan(end+1,end2-end-1),out int pos))continue;
    bool ok=points.Contains(((long)c<<32)+pos);
    if(!ok&&ranges.TryGetValue(c,out var wins))foreach(var win in wins)if(pos>=win.Item1&&pos<=win.Item2){ok=true;break;}
    if(ok)writer.WriteLine(line);
   }
  });
 }
}

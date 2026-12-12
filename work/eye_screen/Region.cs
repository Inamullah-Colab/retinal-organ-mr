// Read the requested genomic window from the source file for dense regional analyses.
using System;
using System.IO;
using System.IO.Compression;
public static class FadsRegion {
 public static void Extract(string src,string dest,int center,int flank) {
  using var f=File.OpenRead(src); using var gz=new GZipStream(f,CompressionMode.Decompress);
  using var r=new StreamReader(gz);using var w=new StreamWriter(dest);
  w.WriteLine(r.ReadLine());string line;
  while((line=r.ReadLine())!=null){
   if(!line.StartsWith("11\t",StringComparison.Ordinal))continue;
   int end=line.IndexOf('\t',3); int p=int.Parse(line.AsSpan(3,end-3));
   if(Math.Abs(p-center)<=flank)w.WriteLine(line);
  }
 }
}

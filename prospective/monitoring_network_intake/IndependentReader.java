import java.io.*;
import java.nio.charset.StandardCharsets;
import java.util.Base64;
import com.healthmarketscience.jackcess.*;
public class IndependentReader {
  static String encode(Object x) {
    return Base64.getEncoder().encodeToString((x==null?"":x.toString()).getBytes(StandardCharsets.UTF_8));
  }
  public static void main(String[] args) throws Exception {
    try(Database db = new DatabaseBuilder(new File(args[0])).setReadOnly(true).open()) {
      for(String[] spec : new String[][] {
        {"tblDeploymentDetection1","ID","DeploymentID","AutoID","ManualIDSpp1","ManualIDSpp2"},
        {"tluSpecies","ID","Code","ScientificName"}
      }) {
        Table t=db.getTable(spec[0]);
        long n=0;
        try(BufferedWriter w=new BufferedWriter(new OutputStreamWriter(new FileOutputStream(args[1]+"/"+spec[0]+".b64.tsv"),StandardCharsets.UTF_8),1048576)) {
          for(Row r:t) {
            for(int i=1;i<spec.length;i++){
              if(i>1)w.write('\t');
              w.write(encode(r.get(spec[i])));
            }
            w.newLine();n++;
          }
        }
        System.out.println(spec[0]+" "+t.getRowCount()+" "+n);
      }
    }
  }
}

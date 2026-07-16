
#!/bin/bash

# read URLs from links.txt
while read -r url; do
    # Extract the filename from the URL
    filename=$(basename "$url" | cut -d'?' -f1)

    # download
    wget -O "$filename" "$url"
done < links.txt

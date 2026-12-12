for script in UCSC_pipline_*.sh; do
    # 提取脚本名去掉 .sh 作为输出文件名
    base=$(basename "$script" .sh)
    # nohup 后台运行
    nohup sh "$script" > "${base}.out" 2>&1 &
    echo "$base started with PID $!"
done

